"""Compare two alignments of the same genomes; no truth or consensus inferred."""

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from Bio import AlignIO

from . import __version__
from .boundaries import digest, fresh, write_json, write_table


def table(path, required):
    with Path(path).open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not set(required) <= set(reader.fieldnames or []):
            raise ValueError(f"Missing required columns in {Path(path).name}")
        return list(reader)


def _resolve(run, name):
    direct = run / name
    if direct.exists():
        return direct
    nested = run / "details" / name
    if nested.exists():
        return nested
    return direct


def load(run, msa):
    run = Path(run)
    msa = Path(msa)
    manifest = json.loads(_resolve(run, "run_manifest.json").read_text(encoding="utf-8"))
    if manifest.get("software") != "PhageVar":
        raise ValueError("Expected a PhageVar analysis manifest")
    if digest(msa) != manifest.get("inputs", {}).get("msa", {}).get("sha256"):
        raise ValueError("Supplied MSA hash does not match the analysis manifest")
    recs = list(AlignIO.read(msa, "fasta"))
    if len({r.id for r in recs}) != len(recs):
        raise ValueError("MSA sequence IDs must be unique")
    genomes = {r.id: str(r.seq).upper().replace("-", "") for r in recs}
    ref = manifest.get("reference_id")
    if ref not in genomes:
        raise ValueError("Reference ID is absent from supplied MSA")
    import hashlib

    if hashlib.sha256(genomes[ref].encode()).hexdigest() != manifest.get("reference_sequence_sha256"):
        raise ValueError("Manifest reference sequence hash does not match MSA")
    normalized = table(
        _resolve(run, "normalized_variants.tsv"),
        ["sample", "variant_id", "class", "normalized_position", "normalized_ref", "normalized_alt", "review_status"],
    )
    raw = table(
        _resolve(run, "variants.tsv"), ["sample", "variant_id", "class", "reference_position_1based", "ref", "alt"]
    )
    if Counter((r["sample"], r["variant_id"], r["class"]) for r in raw) != Counter(
        (r["sample"], r["variant_id"], r["class"]) for r in normalized
    ):
        raise ValueError("Raw and normalized event IDs do not match")
    ids = [r["variant_id"] for r in normalized]
    if len(set(ids)) != len(ids):
        raise ValueError("Variant IDs must be unique within each run")
    if any(r["sample"] not in genomes or r["sample"] == ref for r in normalized):
        raise ValueError("Event sample ID is not a query in the supplied MSA")
    annotation = table(_resolve(run, "annotation_checks.tsv"), ["feature_id", "validation_status", "predicted_protein"])
    if len({r["feature_id"] for r in annotation}) != len(annotation):
        raise ValueError("Feature IDs must be unique for run comparison")
    cds = table(
        _resolve(run, "consequences.tsv"), ["sample", "feature_id", "interpretation_status", "protein_alt", "term"]
    )
    if len({(r["sample"], r["feature_id"]) for r in cds}) != len(cds):
        raise ValueError("Duplicate combined CDS summary row")
    if any(r["sample"] not in genomes or r["feature_id"] not in {a["feature_id"] for a in annotation} for r in cds):
        raise ValueError("Combined CDS row contains unknown sample or feature")
    return manifest, genomes, normalized, cds, annotation, raw


def compare_runs(left, right, left_msa, right_msa, outdir):
    left, right = Path(left), Path(right)
    a, ga, va, ca, aa, rawa = load(left, left_msa)
    b, gb, vb, cb, ab, rawb = load(right, right_msa)
    if set(ga) != set(gb) or ga != gb:
        raise ValueError(
            "Comparison requires identical IDs and ungapped sequences in both MSAs; rotations require an explicit coordinate mapping outside this command"
        )
    if a["reference_id"] != b["reference_id"] or a["reference_sequence_sha256"] != b["reference_sequence_sha256"]:
        raise ValueError("Comparison requires the same selected reference")
    ha = a.get("inputs", {}).get("genbank", {}).get("sha256")
    hb = b.get("inputs", {}).get("genbank", {}).get("sha256")
    if not ha or ha != hb or aa != ab:
        raise ValueError("Comparison requires identical GenBank/annotation inputs")

    def key(r):
        return (r["sample"], r["class"], int(r["normalized_position"]), r["normalized_ref"], r["normalized_alt"])

    ma, mb = defaultdict(list), defaultdict(list)
    for r in va:
        ma[key(r)].append(r)
    for r in vb:
        mb[key(r)].append(r)
    alleles = []
    for k in sorted(set(ma) | set(mb)):
        la, lb = ma[k], mb[k]
        status = (
            "same_normalized_allele_count"
            if la and len(la) == len(lb)
            else "different_multiplicity"
            if la and lb
            else "left_only"
            if la
            else "right_only"
        )
        alleles.append(
            dict(
                zip(["sample", "class", "normalized_position", "normalized_ref", "normalized_alt"], k),
                left_count=len(la),
                right_count=len(lb),
                left_variant_ids=";".join(r["variant_id"] for r in la),
                right_variant_ids=";".join(r["variant_id"] for r in lb),
                comparison_status=status,
                left_source_review_statuses=";".join(sorted({r["review_status"] for r in la})),
                right_source_review_statuses=";".join(sorted({r["review_status"] for r in lb})),
            )
        )
    xa = {(r["sample"], r["feature_id"]): r for r in ca}
    xb = {(r["sample"], r["feature_id"]): r for r in cb}

    def state(row):
        if row is not None:
            return row["interpretation_status"], row["protein_alt"], row["term"]
        return "no_summary_row", "", "not_reported"

    cds = []
    for sample, fid in sorted(set(xa) | set(xb)):
        sa, pa, ta = state(xa.get((sample, fid)))
        sb, pb, tb = state(xb.get((sample, fid)))
        resolved = {"evaluated"}
        if sa == "no_summary_row" or sb == "no_summary_row":
            status = "CDS_summary_presence_disagreement"
        elif sa not in resolved or sb not in resolved:
            status = "unresolved_in_one_or_both_runs"
        elif pa != pb:
            status = "protein_disagreement"
        elif ta != tb:
            status = "same_protein_terms_differ"
        else:
            status = "same_protein_and_terms"
        cds.append(
            {
                "sample": sample,
                "feature_id": fid,
                "left_status": sa,
                "right_status": sb,
                "left_term": ta,
                "right_term": tb,
                "protein_equal": pa == pb if sa in resolved and sb in resolved else "",
                "comparison_status": status,
                "left_protein": pa,
                "right_protein": pb,
            }
        )
    from .haplotypes import audit as audit_haplotypes

    hap_a = {r["sample"]: r for r in audit_haplotypes(ga[a["reference_id"]], ga, a["reference_id"], rawa)}
    hap_b = {r["sample"]: r for r in audit_haplotypes(gb[b["reference_id"]], gb, b["reference_id"], rawb)}
    haplotypes = []
    for sample in sorted(hap_a):
        x, y = hap_a[sample], hap_b[sample]
        different_events = Counter(key(r) for r in va if r["sample"] == sample) != Counter(
            key(r) for r in vb if r["sample"] == sample
        )
        if x["status"] == y["status"] == "exact_sequence_match":
            status = (
                "equivalent_sequence_different_event_decomposition"
                if different_events
                else "same_sequence_and_normalized_events"
            )
        elif any(r["status"] in {"sequence_mismatch", "invalid_event_set"} for r in [x, y]):
            status = "callset_sequence_inconsistency"
        else:
            status = "not_evaluated_ambiguous_input"
        haplotypes.append(
            {
                "sample": sample,
                "left_audit_status": x["status"],
                "right_audit_status": y["status"],
                "comparison_status": status,
                "normalized_event_keys_differ": different_events,
                "left_expected_sha256": x["expected_sequence_sha256"],
                "right_expected_sha256": y["expected_sequence_sha256"],
                "left_reconstructed_sha256": x["reconstructed_sequence_sha256"],
                "right_reconstructed_sha256": y["reconstructed_sequence_sha256"],
                "left_detail": x["detail"],
                "right_detail": y["detail"],
            }
        )
    changed_samples = sorted(
        {r["sample"] for r in alleles if r["comparison_status"] != "same_normalized_allele_count"}
        | {
            r["sample"]
            for r in cds
            if r["comparison_status"]
            in {"protein_disagreement", "same_protein_terms_differ", "CDS_summary_presence_disagreement"}
        }
    )
    summary = {
        "schema_version": 1,
        "software": "PhageVar",
        "version": __version__,
        "reference_id": a["reference_id"],
        "query_samples": len(ga) - 1,
        "identical_ungapped_input_sequences_verified": True,
        "same_MSA_file": digest(left_msa) == digest(right_msa),
        "haplotype_comparison_status_counts": dict(Counter(r["comparison_status"] for r in haplotypes)),
        "left_events": len(va),
        "right_events": len(vb),
        "normalized_allele_key_status_counts": dict(Counter(r["comparison_status"] for r in alleles)),
        "matched_event_multiplicity": sum(min(r["left_count"], r["right_count"]) for r in alleles),
        "combined_CDS_status_counts": dict(Counter(r["comparison_status"] for r in cds)),
        "samples_with_allele_or_CDS_summary_disagreement": changed_samples,
        "samples_with_unresolved_CDS": sorted(
            {r["sample"] for r in cds if r["comparison_status"] == "unresolved_in_one_or_both_runs"}
        ),
        "interpretation": "Agreement is computational consistency, not biological validation. Neither run is truth.",
        "limitations": [
            "Only independent SNVs/pure indels are normalized; equivalent complex decompositions can disagree.",
            "Equivalent whole DNA does not resolve protein differences or historical event decomposition.",
            "No consensus calls, ancestral changes, truth-based accuracy, or automatic choice of alignment.",
            "CDS summaries are compared as reported on original alignment placements, not reannotated normalized alleles.",
            "An absent CDS row is flagged as a presence disagreement; no baseline protein is invented.",
            "Unresolved effects and existing end/boundary review statuses remain unresolved even when alleles agree.",
        ],
        "inputs": {},
    }
    for side, run, msa in [("left", left, left_msa), ("right", right, right_msa)]:
        names = [
            "run_manifest.json",
            "normalized_variants.tsv",
            "variants.tsv",
            "consequences.tsv",
            "annotation_checks.tsv",
        ]
        summary["inputs"][side] = {
            "run_name": run.name,
            "msa_sha256": digest(msa),
            "report_sha256": {n: digest(_resolve(run, n)) for n in names},
        }
    out = fresh(outdir)
    write_table(
        out / "allele_comparison.tsv",
        [
            "sample",
            "class",
            "normalized_position",
            "normalized_ref",
            "normalized_alt",
            "left_count",
            "right_count",
            "left_variant_ids",
            "right_variant_ids",
            "comparison_status",
            "left_source_review_statuses",
            "right_source_review_statuses",
        ],
        alleles,
    )
    write_table(
        out / "CDS_comparison.tsv",
        [
            "sample",
            "feature_id",
            "left_status",
            "right_status",
            "left_term",
            "right_term",
            "protein_equal",
            "comparison_status",
            "left_protein",
            "right_protein",
        ],
        cds,
    )
    write_table(
        out / "haplotype_comparison.tsv",
        list(haplotypes[0]) if haplotypes else ["sample", "comparison_status"],
        haplotypes,
    )
    write_json(out / "comparison_summary.json", summary)
    return summary
