import argparse
import json
import sqlite3
import sys

from . import __version__
from .core import analyze


def main():
    parser = argparse.ArgumentParser(prog="phagevar", description="MSA-first phage variant analysis (experimental)")
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(dest="command", required=True)
    cmd = commands.add_parser("analyze", help="Call variants from an aligned FASTA using GenBank annotation")
    cmd.add_argument("--msa", required=True)
    cmd.add_argument("--genbank", required=True)
    cmd.add_argument("--reference-id", help="ID of the sequence in MSA matching ungapped GenBank exactly")
    cmd.add_argument("--outdir", required=True)
    cmd.add_argument(
        "--tree", help="Optional tree with exactly the MSA tip IDs; does not change variant/consequence calls"
    )
    cmd.add_argument("--tree-format", choices=["auto", "newick", "nexus"], default="auto")
    cmd.add_argument(
        "--tree-rooting",
        choices=["unrooted", "as-provided", "midpoint"],
        default="unrooted",
        help="Default unrooted; as-provided declares the supplied root; midpoint requires branch lengths",
    )
    cmd.add_argument(
        "--allow-suspect-msa",
        action="store_true",
        help="Expert diagnostic override for blocked MSA; warnings remain in reports",
    )
    cmd.add_argument(
        "--transl-table",
        default="11",
        help="NCBI translation table ID (e.g. 1, 4, 11, 15) when /transl_table is absent, or 'require' to leave unannotated CDSs unresolved",
    )
    cmd.add_argument(
        "--override-transl-table",
        action="store_true",
        help="Apply --transl-table even when a CDS already has a /transl_table qualifier",
    )
    cmd.add_argument(
        "--layout",
        choices=["clean", "flat"],
        default="clean",
        help="Output folder layout: 'clean' keeps key reports at root and technical files in details/ (default); 'flat' places all files in outdir",
    )
    cmd.add_argument(
        "--prf-predict",
        action="store_true",
        help="Run phage-scoped PRFect prediction (requires 'pip install prfect') and flag predicted PRF sites",
    )
    cmd.add_argument(
        "--allow-non-phage-prf",
        action="store_true",
        help="Allow running PRFect even when the GenBank record does not match bacteriophage metadata",
    )
    for name, help_text in [
        ("align", "Create an optional global affine alignment from unaligned genomes"),
        ("sensitivity", "Align and analyze with two fixed settings; retain sensitivity and review statuses"),
    ]:
        alignment_cmd = commands.add_parser(name, help=help_text)
        alignment_cmd.add_argument(
            "--fasta", required=True, help="Ungapped IUPAC DNA, including the exact GenBank reference"
        )
        alignment_cmd.add_argument("--genbank", required=True)
        alignment_cmd.add_argument(
            "--reference-id", help="Exact FASTA record ID; required when reference sequence is duplicated"
        )
        alignment_cmd.add_argument("--outdir", required=True, help="New output directory")
        if name == "sensitivity":
            alignment_cmd.add_argument(
                "--local-anchors",
                action="store_true",
                help="Add descriptive local sequence support for each reviewed exact CDS part",
            )
            alignment_cmd.add_argument("--local-flank", type=int, default=500)
        if name == "align":
            alignment_cmd.add_argument("--model", choices=["A", "B"], default="A")
    qc_cmd = commands.add_parser("qc", help="Diagnose an MSA without running variants or needing a GenBank")
    qc_cmd.add_argument("--msa", required=True)
    qc_cmd.add_argument("--reference-id", required=True)
    qc_cmd.add_argument("--outdir", required=True)
    for target in [cmd]:
        target.add_argument("--parent", help="Optional parent contig FASTA or GenBank; adds extraction/overlap review")
        target.add_argument("--parent-id", help="Exact parent record ID, if selecting one record")
        target.add_argument("--parent-format", choices=["auto", "fasta", "genbank"], default="auto")
        target.add_argument(
            "--boundary-window", type=int, default=100, help="Heuristic reference-end review window in bases"
        )
    audit_cmd = commands.add_parser("audit", help="Check reference extraction and exact terminal overlaps")
    audit_cmd.add_argument("--genbank", required=True)
    audit_cmd.add_argument("--parent")
    audit_cmd.add_argument("--parent-id")
    audit_cmd.add_argument("--parent-format", choices=["auto", "fasta", "genbank"], default="auto")
    audit_cmd.add_argument("--min-overlap", type=int, default=20)
    audit_cmd.add_argument("--outdir", required=True)
    junction_cmd = commands.add_parser("junction", help="Review a user-supplied local junction alignment")
    junction_cmd.add_argument("--msa", required=True)
    junction_cmd.add_argument("--reference-id", required=True)
    junction_cmd.add_argument("--interval-start", type=int, required=True)
    junction_cmd.add_argument("--interval-end", type=int, required=True)
    junction_cmd.add_argument(
        "--original-fasta", help="Optional ungapped originals with matching query IDs; checks contiguous windows"
    )
    junction_cmd.add_argument("--outdir", required=True)
    norm_cmd = commands.add_parser("normalize", help="Left-normalize existing PhageVar SNV/pure indel event TSV")
    norm_cmd.add_argument("--genbank", required=True)
    norm_cmd.add_argument("--variants", required=True)
    norm_cmd.add_argument("--boundary-window", type=int, default=100)
    norm_cmd.add_argument("--outdir", required=True)
    compare_cmd = commands.add_parser("compare", help="Compare analyses from two alignments of the same genomes")
    compare_cmd.add_argument("--left", required=True, help="Left analyze output directory")
    compare_cmd.add_argument("--right", required=True, help="Right analyze output directory")
    compare_cmd.add_argument("--left-msa", required=True)
    compare_cmd.add_argument("--right-msa", required=True)
    compare_cmd.add_argument("--outdir", required=True)
    review_cmd = commands.add_parser(
        "review", help="Trace differing or unresolved CDS summaries to source events and GenBank coordinates"
    )
    for flag in ["left", "right", "left-msa", "right-msa", "genbank", "outdir"]:
        review_cmd.add_argument("--" + flag, required=True)
    review_cmd.add_argument(
        "--local-anchors",
        action="store_true",
        help="Add descriptive local sequence support for each reviewed exact CDS part",
    )
    review_cmd.add_argument("--local-flank", type=int, default=500)
    local_cmd = commands.add_parser("local-audit", help="Compare local exact anchors and source windows from two MSAs")
    for flag in ["left-msa", "right-msa", "genbank", "reference-id", "regions", "outdir"]:
        local_cmd.add_argument("--" + flag, required=True)
    local_cmd.add_argument("--flank", type=int, default=500)
    summary_cmd = commands.add_parser(
        "summarize", help="Write readable counts and review signals from an existing analysis"
    )
    for flag in ["run", "msa", "genbank", "outdir"]:
        summary_cmd.add_argument("--" + flag, required=True)
    hap_cmd = commands.add_parser(
        "haplotypes", help="Reconstruct full samples from original variant TSV and verify against MSA"
    )
    hap_cmd.add_argument("--msa", required=True)
    hap_cmd.add_argument("--reference-id", required=True)
    hap_cmd.add_argument("--variants", required=True)
    hap_cmd.add_argument("--outdir", required=True)
    db_build = commands.add_parser("db-build", help="Build a separate local curated reference database")
    db_build.add_argument("--manifest", required=True)
    db_build.add_argument("--outdir", required=True)
    db_search = commands.add_parser("db-search", help="Search local database names/accessions/products")
    db_search.add_argument("--database", required=True)
    db_search.add_argument("--query", default="")
    db_search.add_argument("--min-cds", type=int, default=0)
    db_search.add_argument("--limit", type=int, default=50)
    db_search.add_argument("--out", help="Optional new TSV path for returned rows")
    db_verify = commands.add_parser("db-verify", help="Verify database index and stored reference checksums")
    db_verify.add_argument("--database", required=True)
    db_export = commands.add_parser(
        "db-export", help="Export selected original record IDs as unaligned FASTA and separate GenBanks"
    )
    db_export.add_argument("--database", required=True)
    db_export.add_argument("--ids", nargs="+", required=True)
    db_export.add_argument("--outdir", required=True)
    ncbi = commands.add_parser(
        "db-import-ncbi", help="Import a local NCBI Datasets assembly package into a separate database"
    )
    ncbi.add_argument("--dataset", required=True, help="ZIP or extracted dataset directory")
    ncbi.add_argument("--phage-evidence", required=True)
    scope = ncbi.add_mutually_exclusive_group(required=True)
    scope.add_argument("--phage-assemblies", help="Curated assembly accession list, one per line")
    scope.add_argument(
        "--declare-all-phages",
        action="store_true",
        help="Explicitly declare that the entire input assembly set is phage scope",
    )
    ncbi.add_argument(
        "--max-bytes",
        type=int,
        default=20 * 1024**3,
        help="Archive total uncompressed byte limit; directory per-source-file limit",
    )
    ncbi.add_argument("--outdir", required=True)
    run_verify = commands.add_parser(
        "run-verify", help="Check saved analysis output integrity; does not validate biological accuracy"
    )
    run_verify.add_argument("--run", required=True)
    tables_cmd = commands.add_parser("tables", help="List common NCBI translation tables used in phage genomes")
    tables_cmd.add_argument("--all", action="store_true", help="List all NCBI tables supported by Biopython")
    prf_cmd = commands.add_parser(
        "prf", help="Audit a phage GenBank for /ribosomal_slippage and optional PRFect predictions"
    )
    prf_cmd.add_argument("--genbank", required=True)
    prf_cmd.add_argument("--outdir", required=True)
    prf_cmd.add_argument("--run-prfect", action="store_true", help="Also run PRFect (requires 'pip install prfect')")
    prf_cmd.add_argument("--allow-non-phage", action="store_true", help="Override phage-only check for PRFect")
    vis_cmd = commands.add_parser("visualize", help="Generate interactive report.html for an existing PhageVar run")
    vis_cmd.add_argument("--run", required=True)
    vis_cmd.add_argument("--out", help="Optional output HTML path (defaults to <run>/report.html)")
    opts = parser.parse_args()
    try:
        if opts.command == "run-verify":
            from .integrity import verify_run

            report = verify_run(opts.run)
            print(json.dumps(report, indent=2))
            return 0 if report["status"] == "verified" else 2
        if opts.command in {"align", "sensitivity"}:
            from .alignment import align, sensitivity

            kwargs = {"reference_id": opts.reference_id}
            if opts.command == "align":
                kwargs["model"] = opts.model
            if opts.command == "sensitivity":
                kwargs.update(local_anchors=opts.local_anchors, local_flank=opts.local_flank)
            report = (align if opts.command == "align" else sensitivity)(
                opts.fasta, opts.genbank, opts.outdir, **kwargs
            )
            print(json.dumps(report, indent=2))
            return 2 if report["status"] == "blocked" else 0
        if opts.command == "db-import-ncbi":
            from .ncbi_import import import_dataset

            print(
                json.dumps(
                    import_dataset(
                        opts.dataset,
                        opts.outdir,
                        opts.phage_evidence,
                        opts.phage_assemblies,
                        opts.declare_all_phages,
                        opts.max_bytes,
                    ),
                    indent=2,
                )
            )
            return 0
        if opts.command.startswith("db-"):
            from .database import FIELDS, build_database, export_database, search_database, verify_database

            if opts.command == "db-build":
                report = build_database(opts.manifest, opts.outdir)
            elif opts.command == "db-search":
                report = search_database(opts.database, opts.query, opts.min_cds, opts.limit)
                if opts.out:
                    from pathlib import Path

                    from .boundaries import write_table

                    if Path(opts.out).exists() or Path(opts.out).is_symlink():
                        raise ValueError("Choose a new search output TSV path")
                    write_table(opts.out, FIELDS, report["records"])
            elif opts.command == "db-verify":
                report = verify_database(opts.database)
            else:
                report = export_database(opts.database, opts.ids, opts.outdir)
            print(json.dumps(report, indent=2))
            return 2 if report.get("status") == "failed" else 0
        if opts.command == "haplotypes":
            from .haplotypes import audit_alignment

            print(json.dumps(audit_alignment(opts.msa, opts.reference_id, opts.variants, opts.outdir), indent=2))
            return 0
        if opts.command == "summarize":
            from .reporting import summarize

            print(json.dumps(summarize(opts.run, opts.msa, opts.genbank, opts.outdir), indent=2))
            return 0
        if opts.command == "local-audit":
            import csv

            from .local_support import audit

            with open(opts.regions, newline="", encoding="utf-8") as stream:
                reader = csv.DictReader(stream, delimiter="\t")
                if not {"sample", "region", "start", "end"} <= set(reader.fieldnames or []):
                    raise ValueError("Regions TSV requires sample, region, start and end columns")
                regions = list(reader)
            print(
                json.dumps(
                    audit(
                        opts.left_msa,
                        opts.right_msa,
                        opts.genbank,
                        opts.reference_id,
                        regions,
                        opts.outdir,
                        flank=opts.flank,
                    ),
                    indent=2,
                )
            )
            return 0
        if opts.command == "review":
            from .review import review_runs

            print(
                json.dumps(
                    review_runs(
                        opts.left,
                        opts.right,
                        opts.left_msa,
                        opts.right_msa,
                        opts.genbank,
                        opts.outdir,
                        local_anchors=opts.local_anchors,
                        local_flank=opts.local_flank,
                    ),
                    indent=2,
                )
            )
            return 0
        if opts.command == "compare":
            from .comparison import compare_runs

            print(json.dumps(compare_runs(opts.left, opts.right, opts.left_msa, opts.right_msa, opts.outdir), indent=2))
            return 0
        if opts.command == "normalize":
            from .boundaries import digest, fresh, records, write_json, write_table
            from .normalization import FIELDS, normalize_variants, read_variants

            refs = records(opts.genbank, "genbank")
            if len(refs) != 1:
                raise ValueError("Normalization requires a single-record GenBank")
            rows, report = normalize_variants(refs[0], read_variants(opts.variants), opts.boundary_window)
            report["inputs"] = {"genbank_sha256": digest(opts.genbank), "variants_sha256": digest(opts.variants)}
            out = fresh(opts.outdir)
            write_table(out / "normalized_variants.tsv", FIELDS, rows)
            write_json(out / "normalization_summary.json", report)
            print(json.dumps(report, indent=2))
            return 0
        if opts.command == "audit":
            from .boundaries import audit, fresh, write_audit

            report = audit(opts.genbank, opts.parent, opts.parent_id, opts.parent_format, opts.min_overlap)
            write_audit(report, fresh(opts.outdir))
            print(json.dumps(report, indent=2))
            return 0
        if opts.command == "junction":
            from .boundaries import fresh, junction_review, write_json, write_table

            report = junction_review(
                opts.msa, opts.reference_id, opts.interval_start, opts.interval_end, opts.original_fasta
            )
            out = fresh(opts.outdir)
            write_json(out / "junction_review.json", report)
            jfields = (
                list(report["samples"][0])
                if report["samples"]
                else [
                    "sample",
                    "interval_sequence",
                    "interval_length",
                    "definite_substitutions",
                    "inserted_bases",
                    "deleted_bases",
                    "ambiguous_columns",
                    "original_window_continuity",
                    "review_status",
                ]
            )
            write_table(out / "junction_review.tsv", jfields, report["samples"])
            print(json.dumps(report, indent=2))
            return 0
        if opts.command == "qc":
            import hashlib
            from pathlib import Path

            from Bio import AlignIO

            from .msa_qc import assess, write_report

            report = assess(list(AlignIO.read(opts.msa, "fasta")), opts.reference_id)
            report["input_sha256"] = hashlib.sha256(Path(opts.msa).read_bytes()).hexdigest()
            report["analysis_allowed"] = report["status"] != "blocked"
            write_report(report, opts.outdir)
            print(json.dumps(report, indent=2))
            return 2 if report["status"] == "blocked" else 0
        if opts.command == "tables":
            from Bio.Data import CodonTable

            common = {
                1: "Standard (GenBank default when /transl_table is absent)",
                4: "Mycoplasma / Spiroplasma (UGA -> W)",
                11: "Bacterial, Archaeal and Plant Plastid (most tailed phages)",
                15: "Blepharisma / gut-phage TAG reassignment (TAG -> Q)",
            }
            if opts.all:
                out = {
                    tid: CodonTable.unambiguous_dna_by_id[tid].names[0]
                    for tid in sorted(CodonTable.unambiguous_dna_by_id)
                }
            else:
                out = common
            print(json.dumps(out, indent=2))
            return 0
        if opts.command == "prf":
            from Bio import SeqIO

            from .prf import audit_annotated_prf, run_prfect, write_prf_audit

            recs = list(SeqIO.parse(opts.genbank, "genbank"))
            if len(recs) != 1:
                raise ValueError("PhageVar prf requires a single-record GenBank file")
            summary, rows = audit_annotated_prf(recs[0])
            prfect_res = run_prfect(opts.genbank, allow_non_phage=opts.allow_non_phage) if opts.run_prfect else None
            payload = write_prf_audit(summary, rows, opts.outdir, prfect_result=prfect_res, create_dir=True)
            print(json.dumps(payload, indent=2))
            return 0
        if opts.command == "visualize":
            from .visualize import render_report

            html_path = render_report(opts.run, opts.out)
            print(json.dumps({"report": html_path}, indent=2))
            return 0
        if opts.command == "analyze":
            if opts.transl_table == "require":
                if opts.override_transl_table:
                    raise ValueError("--override-transl-table cannot be combined with --transl-table require")
                default_table, force_table, missing_policy = 11, None, "unresolved"
            else:
                try:
                    tid = int(opts.transl_table)
                except ValueError as exc:
                    raise ValueError("--transl-table must be an integer NCBI table ID or 'require'") from exc
                default_table = tid
                force_table = tid if opts.override_transl_table else None
                missing_policy = "default"
            print(
                json.dumps(
                    analyze(
                        opts.msa,
                        opts.genbank,
                        opts.outdir,
                        opts.reference_id,
                        opts.tree,
                        opts.tree_format,
                        opts.tree_rooting,
                        opts.allow_suspect_msa,
                        parent=opts.parent,
                        parent_id=opts.parent_id,
                        parent_format=opts.parent_format,
                        boundary_window=opts.boundary_window,
                        default_table=default_table,
                        force_table=force_table,
                        missing_table_policy=missing_policy,
                        prf_predict=opts.prf_predict,
                        allow_non_phage_prf=opts.allow_non_phage_prf,
                        output_layout=opts.layout,
                    ),
                    indent=2,
                )
            )
    except (ValueError, OSError, RuntimeError, sqlite3.Error) as exc:
        print(f"PhageVar error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
