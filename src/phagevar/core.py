"""MSA-first calls, independent allele effects, and combined sample CDS effects.

Consequences are conditional on the provided alignment. Gap events are not
VCF-normalized indels. Exceptional/partial CDSs remain explicitly unresolved.
"""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

from Bio import AlignIO, SeqIO
from Bio.Data import CodonTable

from . import __version__
from .annotation import audit_cds
from .effects import FIELDS, SUMMARY_FIELDS, evaluate

DNA = set("ACGT")
IUPAC_DNA = set("ACGTRYSWKMBDHVN")


def _write_tsv(path, fields, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def analyze(
    msa,
    genbank,
    outdir,
    reference_id=None,
    tree=None,
    tree_format="auto",
    tree_rooting="unrooted",
    allow_suspect_msa=False,
    parent=None,
    parent_id=None,
    parent_format="auto",
    boundary_window=100,
    default_table=11,
    force_table=None,
    missing_table_policy="default",
    prf_predict=False,
    allow_non_phage_prf=False,
    output_layout="flat",
):
    if int(default_table) not in CodonTable.unambiguous_dna_by_id:
        raise ValueError(f"Unsupported NCBI translation table: {default_table}")
    if force_table is not None and int(force_table) not in CodonTable.unambiguous_dna_by_id:
        raise ValueError(f"Unsupported NCBI translation table: {force_table}")
    if missing_table_policy not in ("default", "unresolved"):
        raise ValueError(f"Unsupported missing_table_policy: {missing_table_policy}")
    if output_layout not in ("flat", "clean"):
        raise ValueError(f"Unsupported output_layout: {output_layout}")
    msa, genbank, outdir = Path(msa), Path(genbank), Path(outdir)
    alignment = AlignIO.read(str(msa), "fasta")
    records = list(alignment)
    if len(records) < 2:
        raise ValueError("MSA must contain at least two aligned sequences")
    if len({r.id for r in records}) != len(records):
        raise ValueError("MSA identifiers must be unique")
    if alignment.get_alignment_length() == 0:
        raise ValueError("MSA must not be empty")
    gb_records = list(SeqIO.parse(str(genbank), "genbank"))
    if len(gb_records) != 1:
        raise ValueError("PhageVar requires a single-record GenBank file")
    reference = gb_records[0]
    refseq = str(reference.seq).upper()
    if set(refseq) - IUPAC_DNA:
        raise ValueError("Reference contains unsupported nucleotide characters")
    candidates = [r for r in records if str(r.seq).upper().replace("-", "") == refseq]
    if reference_id:
        candidates = [r for r in candidates if r.id == reference_id]
    if len(candidates) != 1:
        raise ValueError(
            "Reference match is missing or ambiguous; supply --reference-id and ensure an exact ungapped GenBank sequence match"
        )
    ref = candidates[0]
    refaligned = str(ref.seq).upper()
    if any(set(str(r.seq).upper()) - (IUPAC_DNA | {"-"}) for r in records):
        raise ValueError("Only IUPAC DNA characters and '-' are supported in alignment")
    coord = []
    pos = 0
    for base in refaligned:
        if base != "-":
            pos += 1
            coord.append(pos)
        else:
            coord.append(None)
    if pos != len(refseq):
        raise ValueError("Reference coordinate mapping failed")

    from .boundaries import audit, flag_variants, write_audit, write_table

    if boundary_window < 1:
        raise ValueError("Boundary review window must be positive")
    boundary_report = audit(genbank, parent, parent_id, parent_format)
    from .msa_qc import assess, write_report

    qc = assess(records, ref.id)
    qc["input_sha256"] = hashlib.sha256(msa.read_bytes()).hexdigest()
    qc["override_requested"] = bool(allow_suspect_msa)
    qc["analysis_allowed"] = qc["status"] != "blocked" or bool(allow_suspect_msa)
    tree_data = None
    if tree is not None:
        from .phylogeny import load_tree

        tree_data = load_tree(tree, [r.id for r in records], tree_format, tree_rooting)
    elif tree_rooting != "unrooted":
        raise ValueError("A rooting option requires --tree")
    if any(
        (outdir / name).exists() or (outdir / name).is_symlink() or (outdir / "details" / name).exists()
        for name in ["variants.tsv", "consequences.tsv", "run_manifest.json", "result_checksums.json"]
    ):
        raise ValueError(
            "Output directory contains previous analysis files; choose a fresh --outdir to avoid mixing old and new results"
        )
    write_report(qc, outdir)
    if not qc["analysis_allowed"]:
        raise ValueError(
            "MSA preflight detected a strong orientation or placement mismatch. Analysis stopped before variant calling; inspect msa_qc.json/tsv. Inputs were not changed. Expert diagnostic override: --allow-suspect-msa"
        )

    variants = []
    variable = []
    per_sample = Counter()
    for i in range(len(refaligned)):
        counts = Counter(str(r.seq[i]).upper() for r in records)
        known = [b for b in counts if b in DNA]
        if len(known) > 1 or ("-" in counts and known):
            variable.append(
                {
                    "alignment_column_1based": i + 1,
                    "reference_position_1based": coord[i] or "",
                    "ref_base": refaligned[i],
                    "A": counts.get("A", 0),
                    "C": counts.get("C", 0),
                    "G": counts.get("G", 0),
                    "T": counts.get("T", 0),
                    "gap": counts.get("-", 0),
                    "N": counts.get("N", 0),
                    "other_ambiguity": sum(n for b, n in counts.items() if b in IUPAC_DNA - DNA - {"N"}),
                }
            )

    for sample in records:
        if sample.id == ref.id:
            continue
        seq = str(sample.seq).upper()
        i = 0
        while i < len(refaligned):
            rb, ab = refaligned[i], seq[i]
            if rb in DNA and ab in DNA and rb != ab:
                variants.append(
                    {
                        "sample": sample.id,
                        "class": "SNV",
                        "reference_position_1based": coord[i],
                        "alignment_start_1based": i + 1,
                        "alignment_end_1based": i + 1,
                        "ref": rb,
                        "alt": ab,
                        "status": "called",
                    }
                )
                per_sample[(sample.id, "SNV")] += 1
                i += 1
                continue
            if rb == "-" and ab in DNA:
                start = i
                end = start
                while i < len(seq) and refaligned[i] == "-" and seq[i] in DNA | {"-"}:
                    if seq[i] in DNA:
                        end = i + 1
                    i += 1
                inserted = seq[start:end].replace("-", "")
                variants.append(
                    {
                        "sample": sample.id,
                        "class": "insertion",
                        "reference_position_1based": sum(base != "-" for base in refaligned[:start]),
                        "alignment_start_1based": start + 1,
                        "alignment_end_1based": end,
                        "ref": "",
                        "alt": inserted,
                        "status": "unanchored_gap_event",
                    }
                )
                per_sample[(sample.id, "insertion")] += 1
                continue
            if rb in DNA and ab == "-":
                start = i
                end = start
                while i < len(seq) and refaligned[i] in DNA | {"-"} and seq[i] == "-":
                    if refaligned[i] in DNA:
                        end = i + 1
                    i += 1
                deleted = refaligned[start:end].replace("-", "")
                variants.append(
                    {
                        "sample": sample.id,
                        "class": "deletion",
                        "reference_position_1based": coord[start],
                        "alignment_start_1based": start + 1,
                        "alignment_end_1based": end,
                        "ref": deleted,
                        "alt": "",
                        "status": "alignment_gap_event",
                    }
                )
                per_sample[(sample.id, "deletion")] += 1
                continue
            i += 1

    from .prf import audit_annotated_prf, run_prfect, write_prf_audit

    prf_summary, prf_rows = audit_annotated_prf(reference)
    prfect_result = None
    if prf_predict:
        prfect_result = run_prfect(genbank, allow_non_phage=allow_non_phage_prf)

    cds_features = [f for f in reference.features if f.type == "CDS"]
    audits = [
        dict(
            feature_id=f.qualifiers.get("locus_tag", [f"CDS_{i + 1}"])[0],
            **audit_cds(
                reference,
                f,
                default_table=default_table,
                force_table=force_table,
                missing_table_policy=missing_table_policy,
            ),
        )
        for i, f in enumerate(cds_features)
    ]
    for i, v in enumerate(variants, 1):
        v["variant_id"] = f"PV{i:08d}"
    effects, consequences, joint = evaluate(
        reference,
        records,
        ref.id,
        coord,
        refaligned,
        variants,
        default_table=default_table,
        force_table=force_table,
        missing_table_policy=missing_table_policy,
        prf_predictions=prfect_result["predictions"] if prfect_result else None,
    )

    from .haplotypes import FIELDS as HAPLOTYPE_FIELDS
    from .haplotypes import audit as audit_haplotypes
    from .haplotypes import summarize as summarize_haplotypes

    haplotype_rows = audit_haplotypes(
        refseq, {r.id: str(r.seq).upper().replace("-", "") for r in records}, ref.id, variants
    )
    haplotype_summary = summarize_haplotypes(haplotype_rows)
    from .normalization import write_normalization

    write_normalization(reference, variants, outdir, boundary_window)
    write_table(outdir / "haplotype_audit.tsv", HAPLOTYPE_FIELDS, haplotype_rows)
    (outdir / "haplotype_summary.json").write_text(json.dumps(haplotype_summary, indent=2) + "\n", encoding="utf-8")
    write_audit(boundary_report, outdir)
    boundary_rows = flag_variants(variants, len(refseq), boundary_window)
    write_table(
        outdir / "boundary_variant_review.tsv",
        ["variant_id", "sample", "reference_position_1based", "class", "review_status", "end", "window_bp"],
        boundary_rows,
    )
    _write_tsv(
        outdir / "annotation_checks.tsv",
        [
            "feature_id",
            "strand",
            "translation_table",
            "table_source",
            "codon_start",
            "start_status",
            "protein_convention",
            "validation_status",
            "predicted_protein",
            "supplied_protein",
            "warning",
        ],
        audits,
    )
    _write_tsv(
        outdir / "variants.tsv",
        [
            "sample",
            "class",
            "reference_position_1based",
            "alignment_start_1based",
            "alignment_end_1based",
            "ref",
            "alt",
            "status",
            "variant_id",
        ],
        variants,
    )
    _write_tsv(
        outdir / "variable_sites.tsv",
        [
            "alignment_column_1based",
            "reference_position_1based",
            "ref_base",
            "A",
            "C",
            "G",
            "T",
            "gap",
            "N",
            "other_ambiguity",
        ],
        variable,
    )
    _write_tsv(outdir / "consequences.tsv", SUMMARY_FIELDS, consequences)
    _write_tsv(outdir / "variant_effects.tsv", FIELDS, effects)
    _write_tsv(
        outdir / "joint_codon_effects.tsv",
        [
            "sample",
            "feature_id",
            "variant_ids",
            "scope",
            "codon_position_1based",
            "codon_ref",
            "codon_alt",
            "amino_acid_ref",
            "amino_acid_alt",
            "term",
        ],
        joint,
    )
    _write_tsv(
        outdir / "coordinate_map.tsv",
        ["alignment_column_1based", "reference_position_1based"],
        [{"alignment_column_1based": k + 1, "reference_position_1based": p or ""} for k, p in enumerate(coord)],
    )
    summary = {
        "msa_qc_status": qc["status"],
        "msa_qc_override": bool(allow_suspect_msa),
        "samples": len(records),
        "reference_id": ref.id,
        "reference_accession": reference.id,
        "alignment_columns": alignment.get_alignment_length(),
        "reference_bases": len(refseq),
        "variable_alignment_columns": len(variable),
        "variant_calls": len(variants),
        "variant_classes": dict(Counter(v["class"] for v in variants)),
        "consequences": len(consequences),
        "variant_effect_rows": len(effects),
        "effect_statuses": dict(Counter(e["interpretation_status"] for e in effects)),
        "combined_CDS_statuses": dict(Counter(e["interpretation_status"] for e in consequences)),
        "ambiguous_bases_per_sequence": {
            r.id: sum(b not in DNA and b != "-" for b in str(r.seq).upper()) for r in records
        },
        "per_sample": {
            s.id: dict(Counter({key[1]: n for key, n in per_sample.items() if key[0] == s.id}))
            for s in records
            if s.id != ref.id
        },
    }
    (outdir / "counts.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    def sha256(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()

    manifest = {
        "software": "PhageVar",
        "version": __version__,
        "inputs": {
            "msa": {"name": msa.name, "sha256": sha256(msa)},
            "genbank": {"name": genbank.name, "sha256": sha256(genbank)},
        },
        "reference_id": ref.id,
        "reference_sequence_sha256": hashlib.sha256(refseq.encode()).hexdigest(),
        "limitations": [
            "Single-record GenBank and one exactly matched aligned reference",
            "IUPAC ambiguity characters are retained but not called as definite variants",
            "Gap-runs are alignment events, not VCF-normalized indels",
            "Independent allele effects differ from combined sample effects; do not add them as mutation counts",
            "Joint codons currently limited to CDSs without indel events",
            "Indels are coding projections of alignment gap events, not VCF-normalized alleles",
            "CDS-boundary insertions and partial/exceptional CDSs remain unresolved",
            "Combined CDS translations do not extend beyond annotated boundaries after stop loss",
            "Biological interpretation is conditional on homology and alignment quality",
        ],
    }
    manifest["haplotype_audit"] = {
        "report": "haplotype_audit.tsv",
        "summary": "haplotype_summary.json",
        **haplotype_summary,
    }
    manifest["normalization"] = {
        "alleles": "normalized_variants.tsv",
        "summary": "normalization_summary.json",
        "scope": "independent SNVs and pure indels",
        "effect_coordinate_source": "original alignment events",
    }
    manifest["boundary_review"] = {
        "audit": "boundary_audit.json",
        "variants": "boundary_variant_review.tsv",
        "window_bp": boundary_window,
        "threshold_is_heuristic": True,
        "reference_changed": False,
        "extraction_status": boundary_report["status"],
    }
    if parent:
        manifest["inputs"]["parent"] = {
            "name": Path(parent).name,
            "sha256": sha256(Path(parent)),
            "record_id": parent_id,
            "format": parent_format,
        }
    manifest["msa_qc"] = {"status": qc["status"], "override": bool(allow_suspect_msa), "report": "msa_qc.json"}
    if tree_data is not None:
        from .phylogeny import write_context

        write_context(tree_data[0], tree_data[1], records, coord, outdir)
        manifest["optional_tree"] = tree_data[1]
    manifest["output_layout"] = output_layout
    manifest["translation_table_config"] = {
        "default_table": int(default_table),
        "force_table": int(force_table) if force_table is not None else None,
        "missing_table_policy": missing_table_policy,
    }
    manifest["prf_audit"] = prf_summary
    if prf_predict:
        write_prf_audit(prf_summary, prf_rows, outdir, prfect_result=prfect_result, create_dir=False)
        manifest["prf_audit_files"] = True
    manifest["result_integrity"] = {"inventory": "result_checksums.json", "scope": "completed analyze outputs only"}
    manifest["readable_summary"] = {
        "report": "run_summary.md",
        "visual_report": "report.html",
        "counts_and_definitions": "run_summary.json",
        "samples": "sample_summary.tsv",
        "CDS_translations": "CDS_translation_audit.tsv",
    }
    (outdir / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    from .reporting import write_summary

    write_summary(outdir, msa, genbank, outdir)
    from .visualize import render_report

    render_report(outdir)
    from .integrity import TOP_LEVEL_CLEAN, write_inventory

    if output_layout == "clean":
        details_dir = outdir / "details"
        details_dir.mkdir(exist_ok=True)
        for item in list(outdir.iterdir()):
            if item.is_file() and item.name not in TOP_LEVEL_CLEAN:
                item.replace(details_dir / item.name)

    write_inventory(outdir)
    return summary
