"""Normalize independent definite SNVs and pure indels on a linear reference.

Coordinates retain PhageVar's event convention: deletion/SNV first affected
base is 1-based; insertion position is the number of preceding reference bases.
Anchored columns are a distinct VCF-style representation, not an export of
sample genotypes or a normalization of complex haplotypes.
"""

import csv
from collections import Counter

from .boundaries import write_json, write_table

DNA = set("ACGT")
FIELDS = [
    "sample",
    "variant_id",
    "class",
    "original_position",
    "original_ref",
    "original_alt",
    "normalized_position",
    "normalized_ref",
    "normalized_alt",
    "left_shift_bp",
    "single_event_equivalence_verified",
    "vcf_position",
    "vcf_ref",
    "vcf_alt",
    "vcf_status",
    "original_CDS_ids",
    "normalized_CDS_ids",
    "CDS_overlap_set_changed",
    "original_reference_end_review",
    "normalized_reference_end_review",
    "review_status",
    "effect_coordinate_source",
]


def edit(reference, kind, position, deleted, inserted):
    start = position if kind == "insertion" else position - 1
    return reference[:start] + inserted + reference[start + len(deleted) :]


def normalize_event(reference, variant):
    s = str(reference).upper()
    if not s or set(s) - set("ACGTRYSWKMBDHVN"):
        raise ValueError("Normalization reference must contain only IUPAC DNA")
    kind = variant["class"]
    p = int(variant["reference_position_1based"])
    deleted = variant["ref"].upper()
    inserted = variant["alt"].upper()
    if kind not in {"SNV", "insertion", "deletion"}:
        raise ValueError("Normalization supports SNVs and pure insertion/deletion events only")
    if set(deleted + inserted) - DNA:
        raise ValueError("Only definite A/C/G/T variant alleles can be normalized")
    if kind == "SNV" and (len(deleted) != 1 or len(inserted) != 1 or deleted == inserted):
        raise ValueError("SNV must have two different single-base alleles")
    if kind == "insertion" and (deleted or not inserted):
        raise ValueError("Insertion requires empty ref and nonempty alt")
    if kind == "deletion" and (not deleted or inserted):
        raise ValueError("Deletion requires nonempty ref and empty alt")
    start = p if kind == "insertion" else p - 1
    if start < 0 or start + len(deleted) > len(s) or (kind != "insertion" and start >= len(s)):
        raise ValueError("Variant coordinates fall outside the reference")
    if s[start : start + len(deleted)] != deleted:
        raise ValueError("Variant reference allele does not match GenBank")
    original = edit(s, kind, p, deleted, inserted)
    if kind == "deletion":
        while start and s[start - 1] == deleted[-1]:
            start -= 1
            deleted = s[start : start + len(deleted)]
    elif kind == "insertion":
        while start and s[start - 1] == inserted[-1]:
            start -= 1
            inserted = inserted[-1] + inserted[:-1]
    np = start if kind == "insertion" else start + 1
    if edit(s, kind, np, deleted, inserted) != original:
        raise ValueError("Normalization failed whole-reference single-event equivalence check")
    # Anchoring at reference start uses the next undeleted reference base.
    if kind == "SNV":
        vp, vr, va = np, deleted, inserted
    elif start > 0:
        vp, vr, va = start, s[start - 1] + deleted, s[start - 1] + inserted
    elif kind == "insertion":
        vp, vr, va = 1, s[0], inserted + s[0]
    elif len(deleted) < len(s):
        vp, vr, va = 1, deleted + s[len(deleted)], s[len(deleted)]
    else:
        vp, vr, va = "", "", ""
    vcf_status = "anchored_equivalent" if vp else "whole_reference_deletion_not_representable"
    if vp and set(vr + va) - set("ACGTN"):
        vp, vr, va = "", "", ""
        vcf_status = "ambiguous_anchor_not_representable"
    if vp and s[: vp - 1] + va + s[vp - 1 + len(vr) :] != original:
        raise ValueError("Anchored allele failed sequence equivalence check")
    return {
        "normalized_position": np,
        "normalized_ref": deleted,
        "normalized_alt": inserted,
        "left_shift_bp": p - np,
        "single_event_equivalence_verified": True,
        "vcf_position": vp,
        "vcf_ref": vr,
        "vcf_alt": va,
        "vcf_status": vcf_status,
    }


def cds_ids(features, kind, p, deleted):
    # Insertions touch the flanking bases, including CDS-boundary insertions.
    points = [p - 1, p] if kind == "insertion" else range(p - 1, p - 1 + len(deleted))
    return sorted(fid for fid, f in features if any(point in f.location for point in points))


def near_end(kind, p, deleted, n, window):
    end = p + len(deleted) - 1 if kind == "deletion" else p
    return p <= window or end > n - window or (kind == "insertion" and p >= n - window)


def normalize_variants(reference, variants, window=100):
    if window < 1:
        raise ValueError("Normalization boundary window must be positive")
    s = str(reference.seq).upper()
    features = [
        (f.qualifiers.get("locus_tag", [f"CDS_{i + 1}"])[0], f)
        for i, f in enumerate(f for f in reference.features if f.type == "CDS")
    ]
    rows = []
    seen = set()
    for v in variants:
        if not v.get("sample") or not v.get("variant_id") or v["variant_id"] in seen:
            raise ValueError("Variant sample/ID must be present; variant IDs must be unique")
        seen.add(v["variant_id"])
        p = int(v["reference_position_1based"])
        kind = v["class"]
        norm = normalize_event(s, v)
        before = cds_ids(features, kind, p, v["ref"])
        after = cds_ids(features, kind, norm["normalized_position"], norm["normalized_ref"])
        changed = before != after
        raw_end = near_end(kind, p, v["ref"], len(s), window)
        normalized_end = near_end(kind, norm["normalized_position"], norm["normalized_ref"], len(s), window)
        status = (
            "CDS_boundary_representation_review"
            if changed
            else "reference_end_review"
            if raw_end or normalized_end
            else "left_shifted_effects_remain_on_original_event"
            if norm["left_shift_bp"]
            else "unchanged_representation"
        )
        rows.append(
            {
                "sample": v["sample"],
                "variant_id": v["variant_id"],
                "class": kind,
                "original_position": p,
                "original_ref": v["ref"],
                "original_alt": v["alt"],
                **norm,
                "original_CDS_ids": ";".join(before),
                "normalized_CDS_ids": ";".join(after),
                "CDS_overlap_set_changed": changed,
                "original_reference_end_review": raw_end,
                "normalized_reference_end_review": normalized_end,
                "review_status": status,
                "effect_coordinate_source": "original_alignment_event; normalized_effects_not_computed",
            }
        )
    summary = {
        "schema_version": 1,
        "events": len(rows),
        "indels": sum(r["class"] != "SNV" for r in rows),
        "left_shifted_indels": sum(bool(r["left_shift_bp"]) for r in rows),
        "CDS_overlap_set_changed": sum(r["CDS_overlap_set_changed"] for r in rows),
        "single_event_equivalence_checks": len(rows),
        "boundary_window_bp": window,
        "review_status_counts": dict(Counter(r["review_status"] for r in rows)),
        "effect_coordinate_source": "original alignment events",
        "limitations": [
            "Independent SNVs and pure indels only; not complex-haplotype normalization.",
            "Sequence equivalence does not validate biological variants or alignment quality.",
            "Normalized alleles are not reannotated; existing effects belong to original events.",
            "CDS overlap comparison covers original versus leftmost placement, not all possible repeat placements.",
            "No genotype VCF export. Anchored columns use a separate VCF-style coordinate convention.",
            "Linear reference only; no shifting across reference ends or artificial query joins.",
        ],
    }
    return rows, summary


def write_normalization(reference, variants, outdir, window=100):
    from pathlib import Path

    rows, summary = normalize_variants(reference, variants, window)
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    write_table(out / "normalized_variants.tsv", FIELDS, rows)
    write_json(out / "normalization_summary.json", summary)
    return summary


def read_variants(path):
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        required = {"sample", "variant_id", "class", "reference_position_1based", "ref", "alt"}
        if not required <= set(reader.fieldnames or []):
            raise ValueError("Variant TSV lacks required PhageVar columns")
        return list(reader)
