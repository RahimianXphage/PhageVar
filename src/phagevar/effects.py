"""Reference-relative allele effects and separate aligned-sample CDS effects.

Input indels are alignment gap events, not normalized VCF alleles. No HGVS is
claimed. Independent effects apply one event to reference; combined effects use
all observed changes. Biological validity remains conditional on the MSA.
"""

from collections import defaultdict

from Bio.Data import CodonTable
from Bio.Seq import Seq
from Bio.SeqFeature import ExactPosition

from .annotation import audit_cds, slippage_gap_positions

FIELDS = [
    "sample",
    "variant_id",
    "feature_id",
    "gene",
    "strand",
    "scope",
    "term",
    "interpretation_status",
    "cds_position_1based",
    "codon_position_1based",
    "codon_ref",
    "codon_alt",
    "amino_acid_ref",
    "amino_acid_alt",
    "coding_length_change",
    "protein_ref",
    "protein_alt",
    "warning",
]
SUMMARY_FIELDS = [
    "sample",
    "feature_id",
    "gene",
    "strand",
    "scope",
    "term",
    "interpretation_status",
    "variant_ids",
    "coding_length_ref",
    "coding_length_alt",
    "coding_length_change",
    "net_frame_offset",
    "frameshifting_event_count",
    "protein_ref",
    "protein_alt",
    "warning",
]


def translate(seq, table, initiate):
    # Translate complete codons only; caller reports any trailing remainder.
    p = str(Seq(seq[: len(seq) // 3 * 3]).translate(table=table))
    if initiate and seq[:3] in CodonTable.unambiguous_dna_by_id[table].start_codons and p:
        p = "M" + p[1:]
    return p


def codon_effect(ref, alt, table, at_start=False):
    code = CodonTable.unambiguous_dna_by_id[table]
    aa = translate(ref, table, at_start)
    ab = translate(alt, table, at_start)
    if at_start and ref in code.start_codons:
        if alt not in code.start_codons:
            return "start_lost", aa, ab
        if ref != alt:
            return "initiator_codon_variant", aa, ab
    if aa != "*" and ab == "*":
        return "stop_gained", aa, ab
    if aa == "*" and ab != "*":
        return "stop_lost", aa, ab
    if aa == "*" and ab == "*":
        return "stop_retained_variant", aa, ab
    return ("synonymous_variant" if aa == ab else "missense_variant"), aa, ab


def model(record, feature, index, default_table=11, force_table=None, missing_table_policy="default"):
    positions = list(feature.location)
    audit = audit_cds(
        record,
        feature,
        default_table=default_table,
        force_table=force_table,
        missing_table_policy=missing_table_policy,
    )
    offset = int(feature.qualifiers.get("codon_start", [1])[0]) - 1
    coding = str(feature.extract(record.seq)).upper()
    fid = feature.qualifiers.get("locus_tag", [f"CDS_{index + 1}"])[0]
    bounds = all(
        isinstance(p.start, ExactPosition) and isinstance(p.end, ExactPosition) for p in feature.location.parts
    )
    status = "evaluated"
    if audit["validation_status"] not in ("match", "no_supplied_translation"):
        status = "reference_" + audit["validation_status"]
    elif len(positions) != len(set(positions)):
        status = "reused_reference_positions_require_review"
    elif not bounds or offset != 0:
        status = "partial_CDS_not_supported"
    elif feature.location.strand not in (1, -1):
        status = "unsupported_strand"
    table = int(audit["translation_table"]) if audit["translation_table"] != "" else int(default_table)
    src = audit["table_source"]
    assumption = (
        f"Genetic code {table} assumed (transl_table absent)"
        if src == "default_assumption"
        else f"Genetic code {table} selected by operator ({src})"
        if src in ("operator_selected", "operator_override")
        else audit["warning"]
        if src == "missing_unresolved"
        else ""
    )
    has_slippage = "ribosomal_slippage" in feature.qualifiers
    return dict(
        feature=feature,
        positions=positions,
        index={p: i for i, p in enumerate(positions)},
        coding=coding,
        feature_id=fid,
        gene=feature.qualifiers.get("gene", [fid])[0],
        strand=feature.location.strand,
        table=table,
        initiate=audit["start_status"] == "recognized_start",
        status=status,
        assumption=assumption,
        has_slippage=has_slippage,
        slippage_gaps=set(slippage_gap_positions(feature)) if has_slippage else set(),
    )


def projection(v, m):
    """Return CDS slice replacement, or explicit boundary/complex status."""
    p = int(v["reference_position_1based"])
    kind = v["class"]
    ix = m["index"]
    strand = m["strand"]
    if kind == "SNV":
        if p - 1 not in ix:
            return None
        i = ix[p - 1]
        alt = v["alt"] if strand == 1 else str(Seq(v["alt"]).complement())
        return i, i + 1, alt, ""
    if kind == "deletion":
        indices = sorted(ix[q] for q in range(p - 1, p - 1 + len(v["ref"])) if q in ix)
        if not indices:
            return None
        warning = "Deletion spans noncoding or CDS-boundary bases" if len(indices) != len(v["ref"]) else ""
        if indices != list(range(indices[0], indices[-1] + 1)):
            return indices[0], indices[-1] + 1, "", "complex_join_crossing"
        return indices[0], indices[-1] + 1, "", warning
    # Insertion anchor p is the count of reference bases preceding the event.
    left, right = p - 1, p
    if left not in ix and right not in ix:
        return None
    if left not in ix or right not in ix:
        return 0, 0, "", "boundary_insertion"
    if not any(int(part.start) <= left and right < int(part.end) for part in m["feature"].location.parts):
        return 0, 0, "", "join_boundary_insertion"
    i = max(ix[left], ix[right])
    alt = v["alt"] if strand == 1 else str(Seq(v["alt"]).reverse_complement())
    return i, i, alt, ""


def independent(v, m, proj):
    i, j, inserted, note = proj
    ref = m["coding"]
    table = m["table"]
    row = dict.fromkeys(FIELDS, "")
    row.update(
        sample=v["sample"],
        variant_id=v["variant_id"],
        feature_id=m["feature_id"],
        gene=m["gene"],
        strand=m["strand"],
        scope="independent_reference_allele",
        term="unresolved",
        interpretation_status="evaluated",
        cds_position_1based=i + 1,
        warning="; ".join(x for x in (note, m["assumption"]) if x),
    )
    if m["status"] == "reused_reference_positions_require_review":
        row["cds_position_1based"] = ""
    if m["status"] != "evaluated" or note in ("boundary_insertion", "join_boundary_insertion", "complex_join_crossing"):
        row.update(interpretation_status=m["status"] if m["status"] != "evaluated" else note)
        if note in ("boundary_insertion", "join_boundary_insertion", "complex_join_crossing"):
            row["cds_position_1based"] = ""
        return row
    alt = ref[:i] + inserted + ref[j:]
    delta = len(alt) - len(ref)
    row["coding_length_change"] = delta
    if set(ref + alt) - set("ACGT"):
        row["interpretation_status"] = "ambiguous_CDS"
        return row
    if v["class"] == "SNV":
        k = i // 3 * 3
        cr = ref[k : k + 3]
        ca = alt[k : k + 3]
        if len(cr) != 3:
            row["interpretation_status"] = "incomplete_codon"
            return row
        term, aa, ab = codon_effect(cr, ca, table, m["initiate"] and k == 0)
        row.update(
            term=term,
            codon_position_1based=k // 3 + 1,
            codon_ref=cr,
            codon_alt=ca,
            amino_acid_ref=aa,
            amino_acid_alt=ab,
        )
        return row
    terms = []
    if v["class"] == "deletion" and j - i == len(ref):
        terms.append("feature_ablation")
    if delta % 3:
        terms.append("frameshift_variant")
    else:
        terms.append("inframe_insertion" if delta > 0 else "inframe_deletion")
    if m["initiate"] and i < 3:
        if (
            v["class"] == "deletion"
            or len(alt) < 3
            or alt[:3] not in CodonTable.unambiguous_dna_by_id[table].start_codons
        ):
            terms.append("start_lost")
    if ref[-3:] in CodonTable.unambiguous_dna_by_id[table].stop_codons and j > len(ref) - 3:
        if len(alt) < 3 or alt[-3:] not in CodonTable.unambiguous_dna_by_id[table].stop_codons:
            terms.append("stop_lost")
    if delta % 3 == 0:
        pr = translate(ref, table, m["initiate"])
        pa = translate(alt, table, m["initiate"])
        if "*" in pa[:-1] and "*" not in pr[:-1]:
            terms.append("stop_gained")
    row["term"] = "&".join(dict.fromkeys(terms))
    # Full independent proteins are supplied only for indels; SNVs use codons.
    row.update(protein_ref=translate(ref, table, m["initiate"]), protein_alt=translate(alt, table, m["initiate"]))
    return row


def reconstruct(m, coord, refaligned, sample, col=None):
    """Extract each part in annotated biological order; include internal inserts."""
    if col is None:
        col = {p - 1: k for k, p in enumerate(coord) if p is not None}
    segments = []
    for part in m["feature"].location.parts:
        start, end = int(part.start), int(part.end)
        segment = sample[col[start] : col[end - 1] + 1].replace("-", "")
        if part.strand == -1:
            segment = str(Seq(segment).reverse_complement())
        segments.append(segment)
    return "".join(segments)


def evaluate(
    record,
    records,
    reference_id,
    coord,
    refaligned,
    variants,
    default_table=11,
    force_table=None,
    missing_table_policy="default",
    prf_predictions=None,
):
    models = [
        model(
            record,
            f,
            i,
            default_table=default_table,
            force_table=force_table,
            missing_table_policy=missing_table_policy,
        )
        for i, f in enumerate(f for f in record.features if f.type == "CDS")
    ]
    # Index genomic bases to every overlapping CDS, never just the first hit.
    by_pos = defaultdict(set)
    slippage_by_pos = defaultdict(set)
    for n, m in enumerate(models):
        for p in m["positions"]:
            by_pos[p].add(n)
        for p in m["slippage_gaps"]:
            slippage_by_pos[p].add(n)
    prf_by_pos = defaultdict(list)
    for pred in prf_predictions or []:
        for p in range(int(pred["start_0based"]), int(pred["end_0based"])):
            prf_by_pos[p].append(pred)
    effects = []
    groups = defaultdict(list)
    for v in variants:
        p = int(v["reference_position_1based"])
        kind = v["class"]
        positions = (
            range(p - 1, p - 1 + len(v["ref"]))
            if kind == "deletion"
            else ([p - 1, p] if kind == "insertion" else [p - 1])
        )
        hits = set().union(*(by_pos[q] for q in positions))
        slip_hits = set().union(*(slippage_by_pos[q] for q in positions)) - hits
        prf_hits = []
        seen_prf = set()
        for q in positions:
            for pred in prf_by_pos.get(q, ()):
                key = (pred.get("start_0based"), pred.get("end_0based"), pred.get("slippery_sequence"))
                if key not in seen_prf:
                    seen_prf.add(key)
                    prf_hits.append(pred)
        if not hits and not slip_hits and not prf_hits:
            row = dict.fromkeys(FIELDS, "")
            row.update(
                sample=v["sample"],
                variant_id=v["variant_id"],
                scope="independent_reference_allele",
                term="outside_CDS",
                interpretation_status="location_only",
                warning="May overlap annotated noncoding features; no regulatory effect inferred",
            )
            effects.append(row)
        for n in sorted(slip_hits):
            m = models[n]
            row = dict.fromkeys(FIELDS, "")
            row.update(
                sample=v["sample"],
                variant_id=v["variant_id"],
                feature_id=m["feature_id"],
                gene=m["gene"],
                strand=m["strand"],
                scope="independent_reference_allele",
                term="ribosomal_slippage_region_variant",
                interpretation_status="ribosomal_slippage_requires_review",
                warning="Variant falls in an excluded gap of a /ribosomal_slippage joined CDS; translational frameshift impact requires specialized modeling",
            )
            effects.append(row)
            groups[(v["sample"], n)].append((v, (0, 0, "", "ribosomal_slippage_region"), row))
        for n in sorted(hits):
            m = models[n]
            proj = projection(v, m)
            if proj is None:
                continue
            row = independent(v, m, proj)
            if prf_hits:
                prf_note = (
                    "Overlaps PRFect predicted PRF region ("
                    + ", ".join(f"dir={x.get('direction', '')} motif={x.get('motif', '')}" for x in prf_hits)
                    + ")"
                )
                row["warning"] = "; ".join(x for x in (row["warning"], prf_note) if x)
            effects.append(row)
            groups[(v["sample"], n)].append((v, proj, row))
        if prf_hits and not hits and not slip_hits:
            prf_note = "; ".join(
                f"PRFect predicted PRF region (dir={x.get('direction', '')}, motif={x.get('motif', '')}, slippery={x.get('slippery_sequence', '')})"
                for x in prf_hits
            )
            row = dict.fromkeys(FIELDS, "")
            row.update(
                sample=v["sample"],
                variant_id=v["variant_id"],
                scope="independent_reference_allele",
                term="predicted_prf_region_variant",
                interpretation_status="prf_prediction_requires_review",
                warning=prf_note,
            )
            effects.append(row)
    summaries = []
    joint = []
    reference_columns = {p - 1: k for k, p in enumerate(coord) if p is not None}
    for s in records:
        if s.id == reference_id:
            continue
        sample = str(s.seq).upper()
        for n, m in enumerate(models):
            events = groups.get((s.id, n), [])
            ref = m["coding"]
            alt = reconstruct(m, coord, refaligned, sample, reference_columns)
            if not events and ref == alt:
                continue
            row = dict.fromkeys(SUMMARY_FIELDS, "")
            delta = len(alt) - len(ref)
            row.update(
                sample=s.id,
                feature_id=m["feature_id"],
                gene=m["gene"],
                strand=m["strand"],
                scope="combined_aligned_sample_CDS",
                term="unresolved",
                interpretation_status="evaluated",
                variant_ids=",".join(v["variant_id"] for v, _, _ in events),
                coding_length_ref=len(ref),
                coding_length_alt=len(alt),
                coding_length_change=delta,
                net_frame_offset=delta % 3,
                frameshifting_event_count=sum("frameshift_variant" in e["term"] for _, _, e in events),
                warning=m["assumption"],
            )
            bad = next(
                (
                    p[3]
                    for _, p, _ in events
                    if p[3] in ("boundary_insertion", "join_boundary_insertion", "complex_join_crossing")
                ),
                None,
            )
            if m["status"] != "evaluated":
                row["interpretation_status"] = m["status"]
            elif bad:
                row["interpretation_status"] = bad
            elif set(ref + alt) - set("ACGT"):
                row["interpretation_status"] = "unsupported"
                row["warning"] += "; Ambiguous sample CDS"
            else:
                pr = translate(ref, m["table"], m["initiate"])
                pa = translate(alt, m["table"], m["initiate"])
                row.update(protein_ref=pr, protein_alt=pa)
                terms = []
                if not alt:
                    terms.append("feature_ablation")
                if row["frameshifting_event_count"]:
                    terms.append("frameshift_variant" if delta % 3 else "frameshift_with_net_frame_restored")
                elif delta:
                    terms.append("inframe_length_change" if delta % 3 == 0 else "frameshift_variant")
                deleted_start = any(v["class"] == "deletion" and p[0] < 3 and p[1] > 0 for v, p, _ in events)
                if m["initiate"] and (
                    deleted_start
                    or len(alt) < 3
                    or alt[:3] not in CodonTable.unambiguous_dna_by_id[m["table"]].start_codons
                ):
                    terms.append("start_lost")
                stop_ref = pr.find("*")
                stop_alt = pa.find("*")
                # Stop position comparisons are conditional on no length/frame change.
                if len(ref) == len(alt) and not row["frameshifting_event_count"]:
                    if stop_alt >= 0 and (stop_ref < 0 or stop_alt < stop_ref):
                        terms.append("stop_gained")
                    if stop_ref >= 0 and (stop_alt < 0 or stop_alt > stop_ref):
                        terms.append("stop_lost")
                if (
                    not row["frameshifting_event_count"]
                    and "*" in pa[:-1]
                    and "*" not in pr[:-1]
                    and "stop_gained" not in terms
                ):
                    terms.append("stop_gained")
                if (
                    not deleted_start
                    and m["initiate"]
                    and ref[:3] != alt[:3]
                    and alt[:3] in CodonTable.unambiguous_dna_by_id[m["table"]].start_codons
                ):
                    terms.append("initiator_codon_variant")
                if pr != pa:
                    terms.append("protein_altering_variant")
                if not terms:
                    terms.append("synonymous_variant" if ref != alt else "no_net_coding_change")
                row["term"] = "&".join(terms)
                if len(alt) % 3:
                    row["warning"] += "; Trailing incomplete codon omitted from protein translation"
                if row["frameshifting_event_count"]:
                    row["warning"] += "; Net frame restoration does not imply restored intervening protein sequence"
            summaries.append(row)
            # Joint codon output combines SNVs only when no indel affects this CDS.
            # Avoid assigning reference codon positions through a shifted frame.
            if (
                events
                and all(v["class"] == "SNV" for v, _, _ in events)
                and row["interpretation_status"] == "evaluated"
            ):
                codons = defaultdict(list)
                for v, p, _ in events:
                    codons[p[0] // 3].append(v["variant_id"])
                for k, ids in sorted(codons.items()):
                    cr = ref[3 * k : 3 * k + 3]
                    ca = alt[3 * k : 3 * k + 3]
                    if len(cr) != 3 or len(ca) != 3:
                        continue
                    term, aa, ab = codon_effect(cr, ca, m["table"], m["initiate"] and k == 0)
                    joint.append(
                        dict(
                            sample=s.id,
                            feature_id=m["feature_id"],
                            variant_ids=",".join(ids),
                            scope="combined_sample_codon",
                            codon_position_1based=k + 1,
                            codon_ref=cr,
                            codon_alt=ca,
                            amino_acid_ref=aa,
                            amino_acid_alt=ab,
                            term=term,
                        )
                    )
    return effects, summaries, joint
