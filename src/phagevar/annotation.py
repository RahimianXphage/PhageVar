"""Non-mutating CDS checks. Overlaps never merge independent coding frames."""

from Bio.Data import CodonTable
from Bio.Seq import Seq
from Bio.SeqFeature import ExactPosition


def gap_overlaps(feature, coord, ref, alt):
    """Deletion at a CDS base or insertion strictly inside one CDS segment.

    Boundary insertions are not assigned automatically. Excluded intervals of
    joined features are not coding sequence.
    """
    positions = set(feature.location)
    for k, p in enumerate(coord):
        if p is not None and p - 1 in positions and alt[k] == "-":
            return True
    left = None
    for k, p in enumerate(coord):
        if p is not None:
            left = p - 1
        elif alt[k] != "-" and left is not None:
            if any(int(part.start) <= left and left + 1 < int(part.end) for part in feature.location.parts):
                return True
    return False


def slippage_gap_positions(feature):
    """Return sorted 0-based reference positions in excluded gaps of same-strand joined parts."""
    parts = list(feature.location.parts)
    if len(parts) < 2:
        return []
    strands = {p.strand for p in parts}
    if len(strands) != 1:
        return []
    strand = next(iter(strands))
    ordered = sorted(parts, key=lambda p: int(p.start))
    gaps = set()
    for left, right in zip(ordered, ordered[1:]):
        l_end, r_start = int(left.end), int(right.start)
        if r_start > l_end and r_start - l_end <= 10:
            gaps.update(range(l_end, r_start))
    return sorted(gaps) if strand in (1, -1) else []


def short_join_gap_bp(feature):
    """Return minimum gap length (0..10 bp) between consecutive same-strand join parts, or None."""
    parts = list(feature.location.parts)
    if len(parts) < 2 or len({p.strand for p in parts}) != 1:
        return None
    ordered = sorted(parts, key=lambda p: int(p.start))
    gaps = [int(right.start) - int(left.end) for left, right in zip(ordered, ordered[1:])]
    short = [g for g in gaps if 0 <= g <= 10]
    return min(short) if short else None


def audit_cds(record, feature, default_table=11, force_table=None, missing_table_policy="default"):
    q = feature.qualifiers
    result = {
        "strand": feature.location.strand,
        "table_source": "qualifier" if "transl_table" in q else "default_assumption",
        "translation_table": "",
        "codon_start": "",
        "validation_status": "not_evaluated",
        "start_status": "not_evaluated",
        "protein_convention": "unresolved",
        "predicted_protein": "",
        "supplied_protein": "".join(q.get("translation", [""])[0].split()),
        "warning": "",
    }
    try:
        if force_table is not None:
            table = int(force_table)
            result["table_source"] = "operator_override" if "transl_table" in q else "operator_selected"
        elif "transl_table" in q:
            table = int(q["transl_table"][0])
            result["table_source"] = "qualifier"
        elif missing_table_policy == "unresolved":
            result["table_source"] = "missing_unresolved"
            result["validation_status"] = "missing_transl_table_requires_review"
            result["warning"] = (
                "Feature lacks /transl_table qualifier; specify --transl-table or annotate /transl_table to evaluate"
            )
            return result
        else:
            table = int(default_table)
            result["table_source"] = "default_assumption"
        offset = int(q.get("codon_start", [1])[0]) - 1
        result.update(translation_table=table, codon_start=offset + 1)
        if offset not in (0, 1, 2):
            raise ValueError("Invalid codon_start")
        code = CodonTable.unambiguous_dna_by_id[table]
        seq = str(feature.extract(record.seq)).upper()[offset:]
        start_part = feature.location.parts[0]
        start_boundary = start_part.end if start_part.strand == -1 else start_part.start
        partial_start = not isinstance(start_boundary, ExactPosition) or offset != 0
        result["start_status"] = (
            "partial_or_offset"
            if partial_start
            else "recognized_start"
            if seq[:3] in code.start_codons
            else "unrecognized_start"
        )
        if "pseudo" in q or "pseudogene" in q:
            result["validation_status"] = "pseudogene"
            return result
        if "ribosomal_slippage" in q:
            result["validation_status"] = "ribosomal_slippage_requires_review"
            result["warning"] = (
                "CDS carries /ribosomal_slippage qualifier; programmed ribosomal frameshifting requires specialized review"
            )
            return result
        if "transl_except" in q or "exception" in q:
            result["validation_status"] = "exception_requires_review"
            return result
        if len(seq) % 3:
            result["validation_status"] = "incomplete_codon"
            return result
        if set(seq) - set("ACGT"):
            result["validation_status"] = "ambiguous_sequence"
            return result
        protein = str(Seq(seq).translate(table=table))
        literal_protein = protein
        # Initiation uses methionine even for recognized alternative starts.
        if result["start_status"] == "recognized_start" and protein:
            protein = "M" + protein[1:]
        result["predicted_protein"] = protein
        normalize = lambda s: s.removesuffix("*")
        supplied = result["supplied_protein"]
        literal_match = bool(supplied) and normalize(literal_protein) == normalize(supplied)
        initiation_match = bool(supplied) and normalize(protein) == normalize(supplied)
        result["protein_convention"] = (
            "both"
            if literal_match and initiation_match
            else "literal_codons"
            if literal_match
            else "initiation_methionine"
            if initiation_match
            else "unresolved"
        )
        result["validation_status"] = (
            "no_supplied_translation"
            if not supplied
            else "match"
            if literal_match or initiation_match
            else "mismatch_requires_review"
        )
        if result["table_source"] == "default_assumption":
            result["warning"] = (
                f"Genetic code {table} assumed because transl_table is absent; no annotation was changed"
            )
        elif result["table_source"] in ("operator_selected", "operator_override"):
            result["warning"] = f"Genetic code {table} selected by operator ({result['table_source']})"
        positions = list(feature.location)
        if len(positions) != len(set(positions)):
            result["warning"] = "; ".join(
                x
                for x in [
                    result["warning"],
                    "Joined CDS reuses reference coordinates; consequence mapping requires explicit support",
                ]
                if x
            )
        if short_join_gap_bp(feature) is not None and "ribosomal_slippage" not in q:
            result["warning"] = "; ".join(
                x
                for x in [
                    result["warning"],
                    "Short-gap joined CDS (<=10 bp); inspect for unannotated programmed ribosomal frameshifting",
                ]
                if x
            )
    except (ValueError, KeyError, TypeError) as exc:
        result["validation_status"] = "invalid_or_unsupported_annotation"
        result["warning"] = str(exc)
    return result
