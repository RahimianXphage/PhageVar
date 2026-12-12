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


def audit_cds(record, feature, default_table=11):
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
        table = int(q.get("transl_table", [default_table])[0])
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
            result["warning"] = "Genetic code 11 assumed because transl_table is absent; no annotation was changed"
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
    except (ValueError, KeyError, TypeError) as exc:
        result["validation_status"] = "invalid_or_unsupported_annotation"
        result["warning"] = str(exc)
    return result
