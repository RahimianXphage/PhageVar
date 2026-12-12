"""Offline curated GenBank catalogue; declarations are not biological proof."""

import csv
import hashlib
import json
import shutil
import sqlite3
import tempfile
from collections import Counter
from pathlib import Path

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

from . import __version__
from .boundaries import digest, write_json, write_table

FIELDS = [
    "record_id",
    "description",
    "organism",
    "length_bp",
    "CDS_count",
    "ambiguous_bases",
    "sequence_sha256",
    "genbank_sha256",
    "fasta_sha256",
    "record_genbank",
    "record_fasta",
    "source_genbank_sha256",
    "source_name",
    "phage_declaration",
    "completeness_declaration",
    "evidence",
]
REQUIRED = ["genbank", "record_id", "is_phage", "completeness", "evidence"]


def manifest_rows(path):
    with Path(path).open(newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not set(REQUIRED) <= set(reader.fieldnames or []):
            raise ValueError("Database manifest requires: " + ", ".join(REQUIRED))
        rows = list(reader)
    if any(None in r or any(r.get(k) is None for k in REQUIRED) for r in rows):
        raise ValueError("Malformed manifest row; preserve all tab-separated columns")
    ids = [r["record_id"].strip() for r in rows]
    if any(not i for i in ids) or len(set(ids)) != len(ids):
        raise ValueError("Manifest record_id values must be nonempty and unique")
    for r in rows:
        if r["is_phage"].strip() not in {"yes", "no", "unknown"} or r["completeness"].strip() not in {
            "complete",
            "partial",
            "unknown",
        }:
            raise ValueError("Use is_phage=yes/no/unknown and completeness=complete/partial/unknown")
    return rows


def build_database(manifest, outdir):
    manifest = Path(manifest).resolve()
    out = Path(outdir).resolve()
    rows = manifest_rows(manifest)
    if out.exists():
        raise ValueError("Choose a new database output directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    rejected = []
    with tempfile.TemporaryDirectory(prefix=out.name + ".building-", dir=out.parent) as tmp:
        stage = Path(tmp) / "bundle"
        stage.mkdir()
        (stage / "records").mkdir()
        db = sqlite3.connect(stage / "catalog.sqlite")
        try:
            db.execute(
                "CREATE TABLE references_catalog ("
                + ", ".join(
                    f
                    + " "
                    + ("INTEGER" if f in {"length_bp", "CDS_count", "ambiguous_bases"} else "TEXT")
                    + (" PRIMARY KEY" if f == "record_id" else "")
                    for f in FIELDS
                )
                + ", products TEXT)"
            )
            for line, r in enumerate(rows, 2):
                r = {k: (v or "").strip() for k, v in r.items()}
                reason = None
                if r["is_phage"] != "yes":
                    reason = "phage_identity_not_declared_yes"
                elif r["completeness"] != "complete":
                    reason = "genome_not_declared_complete"
                elif not r["evidence"]:
                    reason = "missing_declaration_evidence"
                elif not r["genbank"]:
                    reason = "missing_genbank_path"
                if reason:
                    rejected.append(
                        {
                            "manifest_line": line,
                            "record_id": r["record_id"],
                            "source_genbank": r["genbank"],
                            "reason": reason,
                        }
                    )
                    continue
                source = Path(r["genbank"])
                if not source.is_absolute():
                    source = manifest.parent / source
                token = None
                try:
                    matches = [x for x in SeqIO.parse(source, "genbank") if x.id == r["record_id"]]
                    if len(matches) != 1:
                        raise ValueError("record_id must select exactly one GenBank record")
                    record = matches[0]
                    seq = str(record.seq).upper()
                    if not seq or set(seq) - set("ACGTRYSWKMBDHVN"):
                        raise ValueError("Sequence must contain nonempty IUPAC DNA")
                    # CDS interpretation remains the analyze engine's responsibility.
                    token = hashlib.sha256(record.id.encode()).hexdigest()
                    gb_rel = f"records/{token}.genbank"
                    fa_rel = f"records/{token}.fasta"
                    SeqIO.write(record, stage / gb_rel, "genbank")
                    SeqIO.write(
                        SeqRecord(record.seq, id=record.id, description=record.description), stage / fa_rel, "fasta"
                    )
                    cds = [f for f in record.features if f.type == "CDS"]
                    products = " ".join(
                        v
                        for f in record.features
                        for k in ["product", "gene", "locus_tag"]
                        for v in f.qualifiers.get(k, [])
                    )
                    item = dict(
                        record_id=record.id,
                        description=record.description,
                        organism=record.annotations.get("organism", "unknown"),
                        length_bp=len(seq),
                        CDS_count=len(cds),
                        ambiguous_bases=sum(c not in "ACGT" for c in seq),
                        sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),
                        genbank_sha256=digest(stage / gb_rel),
                        fasta_sha256=digest(stage / fa_rel),
                        record_genbank=gb_rel,
                        record_fasta=fa_rel,
                        source_genbank_sha256=digest(source),
                        source_name=source.name,
                        phage_declaration=r["is_phage"],
                        completeness_declaration=r["completeness"],
                        evidence=r["evidence"],
                    )
                    db.execute(
                        "INSERT INTO references_catalog VALUES (" + ",".join("?" for _ in range(len(FIELDS) + 1)) + ")",
                        [item[k] for k in FIELDS] + [products],
                    )
                except (ValueError, OSError, TypeError) as exc:
                    rejected.append(
                        {
                            "manifest_line": line,
                            "record_id": r["record_id"],
                            "source_genbank": r["genbank"],
                            "reason": str(exc),
                        }
                    )
                    for suffix in [".genbank", ".fasta"]:
                        if token is not None:
                            (stage / "records" / (token + suffix)).unlink(missing_ok=True)
            db.execute("CREATE INDEX sequence_hash_index ON references_catalog(sequence_sha256)")
            db.commit()
            accepted = db.execute("SELECT COUNT(*) FROM references_catalog").fetchone()[0]
            distinct = db.execute("SELECT COUNT(DISTINCT sequence_sha256) FROM references_catalog").fetchone()[0]
            db.row_factory = sqlite3.Row
            with (stage / "catalog.tsv").open("w", newline="", encoding="utf-8") as fh:
                writer = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t")
                writer.writeheader()
                for row in db.execute("SELECT " + ",".join(FIELDS) + " FROM references_catalog ORDER BY record_id"):
                    writer.writerow(dict(row))
            missing_cds = db.execute("SELECT COUNT(*) FROM references_catalog WHERE CDS_count=0").fetchone()[0]
        finally:
            db.close()
        write_table(
            stage / "rejected_records.tsv", ["manifest_line", "record_id", "source_genbank", "reason"], rejected
        )
        summary = {
            "schema_version": 1,
            "software": "PhageVar",
            "version": __version__,
            "state": "complete",
            "input_manifest_sha256": digest(manifest),
            "records_requested": len(rows),
            "records_accepted": accepted,
            "records_rejected": len(rejected),
            "distinct_genome_sequences": distinct,
            "records_without_CDS": missing_cds,
            "rejection_reason_counts": dict(Counter(r["reason"] for r in rejected)),
            "index_sha256": digest(stage / "catalog.sqlite"),
            "catalog_tsv_sha256": digest(stage / "catalog.tsv"),
            "policy": "Only explicit is_phage=yes and completeness=complete rows with nonempty evidence are included.",
            "limitations": [
                "Declarations and source annotations are not independent biological validation.",
                "No taxonomy classifier, assembly completeness estimator or live NCBI downloader is implemented.",
                "Records without CDS are retained and identified; coding consequences may be unavailable.",
                "GenBank records are serialized individually; source-file and stored-file hashes are distinct.",
                "Different IDs with identical DNA are retained; duplicate sequence counts are not independent isolates.",
            ],
        }
        write_json(stage / "database_manifest.json", summary)
        stage.rename(out)
    return summary


def open_database(database):
    root = Path(database).resolve()
    manifest = json.loads((root / "database_manifest.json").read_text())
    if not isinstance(manifest, dict) or not {"schema_version", "state", "index_sha256", "catalog_tsv_sha256"} <= set(
        manifest
    ):
        raise ValueError("Malformed database manifest")
    if manifest.get("schema_version") != 1 or manifest.get("state") != "complete":
        raise ValueError("Unsupported or incomplete database")
    if digest(root / "catalog.sqlite") != manifest["index_sha256"]:
        raise ValueError("Database index checksum mismatch")
    db = sqlite3.connect((root / "catalog.sqlite").as_uri() + "?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    return root, manifest, db


def search_database(database, query="", min_cds=0, limit=50):
    if min_cds < 0 or not 1 <= limit <= 1000:
        raise ValueError("min-cds must be nonnegative; limit must be 1..1000")
    root, manifest, db = open_database(database)
    try:
        escaped = query.replace("\\", "\\\\").replace("%", "\\%").replace("_", "\\_")
        pattern = "%" + escaped + "%"
        where = "CDS_count>=? AND (record_id LIKE ? ESCAPE '\\' OR description LIKE ? ESCAPE '\\' OR organism LIKE ? ESCAPE '\\' OR products LIKE ? ESCAPE '\\')"
        args = [min_cds] + [pattern] * 4
        total = db.execute("SELECT COUNT(*) FROM references_catalog WHERE " + where, args).fetchone()[0]
        rows = [
            dict(r)
            for r in db.execute(
                "SELECT "
                + ",".join(FIELDS)
                + " FROM references_catalog WHERE "
                + where
                + " ORDER BY record_id LIMIT ?",
                args + [limit],
            )
        ]
    finally:
        db.close()
    return {"query": query, "total_matches": total, "returned": len(rows), "records": rows}


def checked_file(root, relative, expected):
    relative_path = Path(relative)
    if relative_path.is_absolute() or ".." in relative_path.parts:
        raise ValueError("Database record path must remain relative to database root")
    path = (root / relative_path).resolve()
    if not path.is_relative_to(root):
        raise ValueError("Database record path escapes database root")
    if digest(path) != expected:
        raise ValueError("Stored reference file checksum mismatch: " + relative)
    return path


def verify_database(database):
    root, manifest, db = open_database(database)
    checked = 0
    provenance_checked = 0
    issues = []
    try:
        if db.execute("PRAGMA integrity_check").fetchone()[0] != "ok":
            issues.append("SQLite integrity check failed")
        rows = db.execute("SELECT * FROM references_catalog")
        for row in rows:
            for col, hashcol in [("record_genbank", "genbank_sha256"), ("record_fasta", "fasta_sha256")]:
                try:
                    checked_file(root, row[col], row[hashcol])
                    checked += 1
                except (ValueError, OSError) as exc:
                    issues.append(str(exc))
        if digest(root / "catalog.tsv") != manifest["catalog_tsv_sha256"]:
            issues.append("Catalogue TSV checksum mismatch")
        if manifest.get("import_summary_sha256"):
            try:
                report_path = checked_file(root, "import_summary.json", manifest["import_summary_sha256"])
                report = json.loads(report_path.read_text())
                for name, expected in report["provenance_file_sha256"].items():
                    checked_file(root, name, expected)
                    provenance_checked += 1
            except (ValueError, OSError, KeyError, TypeError) as exc:
                issues.append("Import provenance check failed: " + str(exc))
    finally:
        db.close()
    return {
        "status": "verified" if not issues else "failed",
        "reference_files_checked": checked,
        "provenance_files_checked": provenance_checked,
        "issues": issues,
        "scope": "File/index integrity only; declarations and biology are not independently verified",
    }


def export_database(database, ids, outdir):
    if not ids or len(ids) != len(set(ids)):
        raise ValueError("Select one or more distinct record IDs")
    root, manifest, db = open_database(database)
    selected = []
    files = []
    try:
        for record_id in ids:
            row = db.execute(
                "SELECT " + ",".join(FIELDS) + " FROM references_catalog WHERE record_id=?", [record_id]
            ).fetchone()
            if row is None:
                raise ValueError("Record ID not found: " + record_id)
            item = dict(row)
            selected.append(item)
            files.append(
                (
                    checked_file(root, item["record_genbank"], item["genbank_sha256"]),
                    checked_file(root, item["record_fasta"], item["fasta_sha256"]),
                )
            )
    finally:
        db.close()
    out = Path(outdir).resolve()
    if out.exists():
        raise ValueError("Choose a new export directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=out.name + ".export-", dir=out.parent) as tmp:
        stage = Path(tmp) / "selection"
        stage.mkdir()
        (stage / "records").mkdir()
        with (stage / "genomes.fasta").open("wb") as combined:
            for item, (gb, fa) in zip(selected, files):
                shutil.copyfile(gb, stage / item["record_genbank"])
                shutil.copyfile(fa, stage / item["record_fasta"])
                combined.write(fa.read_bytes())
        if len(selected) == 1:
            shutil.copyfile(files[0][0], stage / "reference.genbank")
        write_table(stage / "selection.tsv", FIELDS, selected)
        result = {
            "software": "PhageVar",
            "version": __version__,
            "records_exported": len(selected),
            "record_ids": ids,
            "source_database_manifest_sha256": digest(root / "database_manifest.json"),
            "combined_fasta_sha256": digest(stage / "genomes.fasta"),
            "single_reference_genbank": "reference.genbank" if len(selected) == 1 else None,
            "note": "FASTA is unaligned; related genomes require a validated MSA before analyze. Each selected GenBank is separate.",
        }
        write_json(stage / "export_manifest.json", result)
        stage.rename(out)
    return result
