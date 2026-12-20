"""Readable counts with explicit units; never combine consequences as mutations."""

import json
from collections import Counter
from pathlib import Path

from Bio import SeqIO

from . import __version__
from .boundaries import digest, write_json, write_table
from .comparison import _resolve, load, table

DEFINITIONS = {
    "query_records": "MSA records other than the selected reference; duplicate genomes are retained, not independent isolates.",
    "sample_event_records": "Original variant rows across query samples; each SNV or contiguous gap run is one alignment event.",
    "SNV_calls": "Definite single-base alternate calls summed over query records.",
    "distinct_SNV_reference_sites": "Distinct reference positions with at least one reported SNV in any query.",
    "distinct_SNV_site_alleles": "Distinct position, reference-base, alternate-base tuples, ignoring sample.",
    "distinct_normalized_sequence_alleles": "Distinct class, position, reference, alternate tuples after independent normalization, ignoring sample; not historical events.",
    "insertion_event_records": "Original insertion gap-run records summed over query samples.",
    "distinct_insertion_anchors": "Distinct original insertion anchors, ignoring sample; anchor p is after reference base p, and 0 is before base 1.",
    "inserted_query_bases_across_calls": "Sum of inserted string lengths over original sample-event records; includes repetitions across samples.",
    "deletion_event_records": "Original deletion gap-run records summed over query samples.",
    "distinct_deleted_reference_positions": "Union of original deleted reference positions across samples; may overlap reported SNV sites in other queries.",
    "deleted_reference_bases_across_calls": "Sum of deleted string lengths over original sample-event records, including repetitions across samples.",
    "independent_effect_rows": "Per-event effect rows, including every affected CDS and outside-CDS location rows. Not a mutation count.",
    "combined_sample_CDS_rows": "Combined sample-feature projections; these are separate from independent event effects.",
    "distinct_reported_CDS_features": "Union of nonempty feature IDs in independent effects and combined CDS summaries.",
    "distinct_reported_gene_labels": "Distinct nonempty gene labels in either consequence table; reused names may refer to multiple loci, and missing names may use feature IDs.",
    "events_without_reported_CDS_effect": "Original events with no nonempty CDS feature ID in independent effects; not evidence of biological nonfunction.",
    "unresolved_combined_CDS_rows": "Combined CDS rows whose interpretation status is not evaluated.",
}
INPUT_ROLES = {
    "MSA": "Determines observed base/gap placements and therefore reference-relative event representation; QC does not certify homology.",
    "GenBank": "Must match the selected reference sequence exactly; supplies CDS coordinates, strands, genetic codes and annotation uncertainty.",
    "tree": "Optional descriptive topology/parsimony context. Rooting does not change the existing variant or protein consequence calls or establish ancestral mutations.",
    "parent_contig": "Optional extraction and boundary context; does not edit or extend the reference.",
    "alternative_MSA": "Optional comparison/sensitivity input; can reveal representation-dependent calls without selecting a biological truth.",
}
SOURCE_FILES = [
    "run_manifest.json",
    "counts.json",
    "variants.tsv",
    "normalized_variants.tsv",
    "consequences.tsv",
    "variant_effects.tsv",
    "annotation_checks.tsv",
    "msa_qc.json",
    "haplotype_audit.tsv",
    "boundary_variant_review.tsv",
]


def _count(items):
    return dict(Counter(items))


def _md(value):
    # Keep user-supplied sample/feature labels inside one Markdown table cell.
    return (
        str(value)
        .replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace("|", "&#124;")
        .replace("\r", " ")
        .replace("\n", " ")
    )


def write_summary(run, msa, genbank, outdir):
    """Internal writer: verify source identities and basic ledger consistency."""
    run, outdir = Path(run), Path(outdir)
    manifest, genomes, normalized, cds, annotations, raw = load(run, msa)
    if digest(genbank) != manifest["inputs"]["genbank"]["sha256"]:
        raise ValueError("Summary requires the exact analyzed GenBank file")
    refs = list(SeqIO.parse(genbank, "genbank"))
    refid = manifest["reference_id"]
    if len(refs) != 1 or str(refs[0].seq).upper() != genomes[refid]:
        raise ValueError("Summary reference/GenBank identity mismatch")
    counts = json.loads(_resolve(run, "counts.json").read_text(encoding="utf-8"))
    queries = sorted(set(genomes) - {refid})
    if counts["variant_calls"] != len(raw) or counts["variant_classes"] != _count(r["class"] for r in raw):
        raise ValueError("Stored counts do not match original event records")
    if (
        counts["reference_id"] != refid
        or counts["samples"] != len(genomes)
        or set(counts["per_sample"]) != set(queries)
    ):
        raise ValueError("Stored reference/sample counts do not match the MSA")
    byid = {r["variant_id"]: r for r in raw}
    for row in normalized:
        original = byid[row["variant_id"]]
        if (row["sample"], row.get("original_position"), row.get("original_ref"), row.get("original_alt")) != (
            original["sample"],
            original["reference_position_1based"],
            original["ref"],
            original["alt"],
        ):
            raise ValueError("Normalized ledger does not retain matching original alleles")
    effects = table(
        _resolve(run, "variant_effects.tsv"),
        ["sample", "variant_id", "feature_id", "gene", "term", "interpretation_status"],
    )
    feature_ids = {r["feature_id"] for r in annotations}
    for row in effects:
        if row["variant_id"] not in byid or byid[row["variant_id"]]["sample"] != row["sample"]:
            raise ValueError("Effect event/sample ID is not in the original ledger")
        if row["feature_id"] and row["feature_id"] not in feature_ids:
            raise ValueError("Effect feature ID is absent from the annotation audit")
    if counts["variant_effect_rows"] != len(effects) or counts["consequences"] != len(cds):
        raise ValueError("Stored effect/CDS counts do not match their tables")
    qc = json.loads(_resolve(run, "msa_qc.json").read_text(encoding="utf-8"))
    qrows = {r["sample"]: r for r in qc["reference_comparisons"]}
    hap = table(_resolve(run, "haplotype_audit.tsv"), ["sample", "status"])
    hrows = {r["sample"]: r for r in hap}
    boundary = table(_resolve(run, "boundary_variant_review.tsv"), ["sample", "variant_id", "review_status"])
    if set(qrows) != set(queries) or set(hrows) != set(queries):
        raise ValueError("QC/haplotype sample inventory differs from the MSA")
    deleted = set()
    for row in raw:
        if row["class"] == "deletion":
            start = int(row["reference_position_1based"])
            deleted.update(range(start, start + len(row["ref"])))
    snvs = [r for r in raw if r["class"] == "SNV"]
    ins = [r for r in raw if r["class"] == "insertion"]
    dels = [r for r in raw if r["class"] == "deletion"]
    affected = {r["feature_id"] for r in effects + cds if r["feature_id"]}
    genes = {r.get("gene", "") for r in effects + cds if r.get("gene", "")}
    supported = {r["variant_id"] for r in effects if r["feature_id"]}
    metrics = {
        "query_records": len(queries),
        "sample_event_records": len(raw),
        "SNV_calls": len(snvs),
        "distinct_SNV_reference_sites": len({r["reference_position_1based"] for r in snvs}),
        "distinct_SNV_site_alleles": len({(r["reference_position_1based"], r["ref"], r["alt"]) for r in snvs}),
        "distinct_normalized_sequence_alleles": len(
            {(r["class"], r["normalized_position"], r["normalized_ref"], r["normalized_alt"]) for r in normalized}
        ),
        "insertion_event_records": len(ins),
        "distinct_insertion_anchors": len({r["reference_position_1based"] for r in ins}),
        "inserted_query_bases_across_calls": sum(len(r["alt"]) for r in ins),
        "deletion_event_records": len(dels),
        "distinct_deleted_reference_positions": len(deleted),
        "deleted_reference_bases_across_calls": sum(len(r["ref"]) for r in dels),
        "independent_effect_rows": len(effects),
        "combined_sample_CDS_rows": len(cds),
        "distinct_reported_CDS_features": len(affected),
        "distinct_reported_gene_labels": len(genes),
        "events_without_reported_CDS_effect": len(set(byid) - supported),
        "unresolved_combined_CDS_rows": sum(r["interpretation_status"] != "evaluated" for r in cds),
    }
    from .protein_audit import write_audit

    # Public summaries stage output; new analyses call this after source files exist.
    outdir.mkdir(parents=True, exist_ok=True)
    protein_rows, protein_summary = write_audit(cds, outdir / "CDS_translation_audit.tsv")
    samples = []
    for sample in queries:
        events = [r for r in raw if r["sample"] == sample]
        cls = Counter(r["class"] for r in events)
        if counts["per_sample"][sample] != dict(cls):
            raise ValueError("Stored per-sample event counts differ from ledger")
        samples.append(
            {
                "sample": sample,
                "SNV_calls": cls["SNV"],
                "insertion_events": cls["insertion"],
                "deletion_events": cls["deletion"],
                "total_events": len(events),
                "ambiguous_bases": sum(c not in "ACGT" for c in genomes[sample]),
                "unresolved_combined_CDS_rows": sum(
                    r["sample"] == sample and r["interpretation_status"] != "evaluated" for r in cds
                ),
                "reference_end_event_records": sum(
                    r["sample"] == sample and r["review_status"] == "reference_end_review" for r in boundary
                ),
                "combined_CDS_internal_stop_rows": sum(
                    r["sample"] == sample and r["alternate_internal_stop_observed"] is True for r in protein_rows
                ),
                "frame_restored_with_internal_stop_rows": sum(
                    r["sample"] == sample and r["frame_restored_with_internal_stop"] is True for r in protein_rows
                ),
                "msa_qc_flags": ";".join(qrows[sample]["flags"]),
                "haplotype_audit_status": hrows[sample]["status"],
            }
        )
    annotation_statuses = _count(r["validation_status"] for r in annotations)
    summary = {
        "software": "PhageVar",
        "version": __version__,
        "source_analysis_version": manifest["version"],
        "schema_version": 1,
        "reference_ambiguous_bases": sum(c not in "ACGT" for c in genomes[refid]),
        "reference_id": refid,
        "reference_accession": refs[0].id,
        "metrics": metrics,
        "definitions": DEFINITIONS,
        "protein_translation_audit": protein_summary,
        "msa_qc_status": qc["status"],
        "msa_qc_override": manifest["msa_qc"]["override"],
        "annotation_status_counts": annotation_statuses,
        "annotation_warning_rows": sum(bool(r["warning"]) for r in annotations),
        "independent_effect_status_counts": _count(r["interpretation_status"] for r in effects),
        "combined_CDS_status_counts": _count(r["interpretation_status"] for r in cds),
        "normalization_review_status_counts": _count(r["review_status"] for r in normalized),
        "haplotype_audit_status_counts": _count(r["status"] for r in hap),
        "input_roles": INPUT_ROLES,
        "optional_tree": manifest.get("optional_tree"),
        "parent_context_present": "parent" in manifest["inputs"],
        "source_report_sha256": {name: digest(_resolve(run, name)) for name in SOURCE_FILES},
        "input_sha256": {"msa": digest(msa), "genbank": digest(genbank)},
        "limitations": [
            "Counts describe the supplied alignment and annotation, not historical mutation events or functional damage.",
            "Units overlap; site counts, sample calls, independent effects and combined CDS rows must not be summed.",
            "Term memberships may co-occur in one row; no summed consequence count is a mutation total.",
            "Input hashes and ledger checks establish source consistency, not biological accuracy or complete tamper detection.",
            "Unresolved consequences and source warnings remain unresolved. Outside-CDS is not evidence of nonfunction.",
            "Full sequence reconstruction is deferred for ambiguous input; agreement does not establish homology.",
        ],
    }
    write_json(outdir / "run_summary.json", summary)
    sample_fields = (
        list(samples[0])
        if samples
        else [
            "sample",
            "SNV_calls",
            "insertion_events",
            "deletion_events",
            "total_events",
            "ambiguous_bases",
            "unresolved_combined_CDS_rows",
            "reference_end_event_records",
            "combined_CDS_internal_stop_rows",
            "frame_restored_with_internal_stop_rows",
            "msa_qc_flags",
            "haplotype_audit_status",
        ]
    )
    write_table(outdir / "sample_summary.tsv", sample_fields, samples)
    lines = [
        "# PhageVar run summary",
        "",
        f"Reference: {_md(refid)} ({_md(refs[0].id)}). Query records: {len(queries)}. Source analysis: {_md(manifest['version'])}.",
        "",
        "These counts are conditional on the supplied alignment and annotation. Duplicate genomes remain separate query records.",
        "Ambiguous reference bases: " + str(summary["reference_ambiguous_bases"]) + ".",
        "",
        "| Count | Value | Unit and rule |",
        "|---|---:|---|",
    ]
    lines += [f"| {_md(key)} | {value} | {_md(DEFINITIONS[key])} |" for key, value in metrics.items()]
    restored_stops = [r for r in protein_rows if r["frame_restored_with_internal_stop"] is True]
    stop_detail = []
    if restored_stops:
        stop_detail = [
            "",
            "Restored-frame rows with internal-stop observations (first 20 in source order):",
            "",
            "| Query | CDS | First alternate stop index | Reference / alternate prefix lengths |",
            "|---|---|---:|---:|",
        ]
        stop_detail += [
            f"| {_md(r['sample'])} | {_md(r['feature_id'])} | {r['alternate_first_stop_translation_index_1based']} | {r['reference_prefix_characters']} / {r['alternate_prefix_characters']} |"
            for r in restored_stops[:20]
        ]
        stop_detail += [
            "",
            "All rows, including unresolved observations, remain in `CDS_translation_audit.tsv`. This display order is not a severity ranking.",
        ]
    lines += [
        "",
        "## Review signals",
        "",
        f"MSA QC: {_md(qc['status'])}. Expert override recorded: {bool(manifest['msa_qc']['override'])}.",
        f"Unresolved combined CDS rows: {metrics['unresolved_combined_CDS_rows']}. Annotation rows with warnings: {summary['annotation_warning_rows']}.",
        "",
        "Per-sample event counts, ambiguity, source QC flags, end-window events and reconstruction states are in `sample_summary.tsv`. These are review signals, not a ranked biological risk score.",
        "",
        "Reference annotation validation states: "
        + _md(json.dumps(summary["annotation_status_counts"], sort_keys=True))
        + ". These are computational annotation checks, not experimental confirmation.",
        "",
        "Combined CDS interpretation states: "
        + _md(json.dumps(summary["combined_CDS_status_counts"], sort_keys=True))
        + ".",
        "",
        "Full-sequence reconstruction states: "
        + _md(json.dumps(summary["haplotype_audit_status_counts"], sort_keys=True))
        + ".",
        "",
        "## Reported protein translations",
        "",
        "Alternate translations with an internal stop: "
        + str(protein_summary["alternate_internal_stop_rows"])
        + ". Existing net-frame-restoration rows: "
        + str(protein_summary["net_frame_restoration_rows"])
        + ".",
        "Restored-frame rows with an internal stop: "
        + str(protein_summary["frame_restored_with_internal_stop_rows"])
        + ". Restored-frame rows with changed full translations: "
        + str(protein_summary["frame_restored_translation_differs_rows"])
        + ".",
        "",
        "The detailed `CDS_translation_audit.tsv` retains first-stop translation indices, prefixes, literal equality and source interpretation states. Internal stops are observations of the supplied projection; they are not automatically new stop-gain labels or evidence of expressed truncation. Net frame restoration does not establish protein or functional rescue. Unresolved rows retain blank observation fields.",
        "",
        "Stop indices are positions in the reported alternate/reference strings, not HGVS or homologous reference residue coordinates. No sequence is extended beyond its annotated CDS.",
        *stop_detail,
        "",
        "## Input impact",
        "",
        "| Input | Effect on interpretation |",
        "|---|---|",
    ]
    lines += [f"| {_md(key)} | {_md(value)} |" for key, value in INPUT_ROLES.items()]
    tree = manifest.get("optional_tree")
    lines += [
        "",
        (
            "Tree supplied; rooting mode: "
            + _md(tree["rooting_mode"])
            + ". No ancestral or directed branch mutations were inferred."
        )
        if tree
        else "No tree was supplied. Variant and consequence reporting does not require a tree.",
        "",
        "Parent-contig context supplied: " + str(summary["parent_context_present"]) + ".",
        "",
        "## Reading the outputs",
        "",
        "`variants.tsv` stores original sample events. `normalized_variants.tsv` stores independent normalized alleles; their effects remain attached to original alignment placements. `variant_effects.tsv` describes independent event effects. `consequences.tsv` describes combined sample-CDS projections. Neither consequence table is a mutation ledger.",
        "",
        "Each single-event class count is exclusive, but genomic position unions and consequence rows overlap. Do not add site counts to per-sample calls or sum gene consequences as SNPs.",
        "",
        "This report performs source identity and ledger checks. It does not rerun alignment, choose a correct annotation, or resolve uncertain effects. Machine-readable definitions and source hashes are in `run_summary.json`.",
    ]
    (outdir / "run_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return summary


def summarize(run, msa, genbank, outdir):
    from .alignment import _output

    with _output(outdir) as output:
        result = write_summary(run, msa, genbank, output)
    return result
