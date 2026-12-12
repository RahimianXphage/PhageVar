"""Import the NCBI Datasets assembly-report/GenBank layout, without networking.

Phage scope must be explicitly declared. Assembly completeness is not inherited
by individual contigs: multi-record GenBanks are excluded for manual review.
"""

import csv
import json
import re
import shutil
import stat
import tempfile
import zipfile
from collections import Counter
from pathlib import Path, PurePosixPath

from Bio import SeqIO

from . import __version__
from .boundaries import digest, write_json, write_table
from .database import REQUIRED, build_database


class Package:
    def __init__(self, path, max_bytes):
        self.path = Path(path).resolve()
        self.z = None
        self.entries = {}
        self.max_bytes = max_bytes

    def __enter__(self):
        if self.max_bytes < 1:
            raise ValueError("Maximum package bytes must be positive")
        if self.path.is_dir():
            candidates = [
                self.path / p
                for p in [
                    "ncbi_dataset/data/assembly_data_report.jsonl",
                    "data/assembly_data_report.jsonl",
                    "assembly_data_report.jsonl",
                ]
            ]
            reports = [p for p in candidates if p.is_file()]
            if len(reports) != 1:
                raise ValueError("Expected exactly one supported assembly_data_report.jsonl layout")
            report = reports[0].resolve()
            if not report.is_relative_to(self.path):
                raise ValueError("Metadata path escapes package root")
            self.base = report.parent
            self.report = "assembly_data_report.jsonl"
        else:
            try:
                self.z = zipfile.ZipFile(self.path)
                total = 0
                for info in self.z.infolist():
                    p = PurePosixPath(info.filename)
                    if p.is_absolute() or ".." in p.parts or "\\" in info.filename or (p.parts and ":" in p.parts[0]):
                        raise ValueError("Unsafe archive member path")
                    if stat.S_ISLNK(info.external_attr >> 16):
                        raise ValueError("Archive symlinks are not supported")
                    if info.is_dir():
                        continue
                    name = str(p)
                    if name in self.entries:
                        raise ValueError("Duplicate archive member path")
                    total += info.file_size
                    if total > self.max_bytes:
                        raise ValueError("Archive exceeds configured uncompressed byte limit")
                    self.entries[name] = info
                reports = [name for name in self.entries if PurePosixPath(name).name == "assembly_data_report.jsonl"]
                if len(reports) != 1:
                    raise ValueError("Expected exactly one assembly_data_report.jsonl in archive")
                self.base = PurePosixPath(reports[0]).parent
                self.report = "assembly_data_report.jsonl"
            except (zipfile.BadZipFile, ValueError) as exc:
                if self.z:
                    self.z.close()
                raise ValueError(str(exc)) from exc
        return self

    def copy(self, relative, destination):
        dest = Path(destination)
        dest.parent.mkdir(parents=True, exist_ok=True)
        relative = PurePosixPath(relative)
        if relative.is_absolute() or ".." in relative.parts:
            raise ValueError("Unsafe package-relative path")
        if self.z:
            name = str(self.base / relative)
            if name not in self.entries:
                return False
            try:
                with self.z.open(self.entries[name]) as source, dest.open("wb") as target:
                    shutil.copyfileobj(source, target)
            except (zipfile.BadZipFile, RuntimeError) as exc:
                raise ValueError("Unreadable archive member: " + str(exc)) from exc
        else:
            source = (self.base / str(relative)).resolve()
            if not source.is_relative_to(self.path):
                raise ValueError("Source path escapes package root")
            if not source.is_file():
                return False
            if source.stat().st_size > self.max_bytes:
                raise ValueError("Source file exceeds configured byte limit")
            shutil.copyfile(source, dest)
        return True

    def __exit__(self, *args):
        if self.z:
            self.z.close()


def selected_ids(path):
    if path is None:
        return None
    ids = [
        line.strip()
        for line in Path(path).read_text(encoding="utf-8-sig").splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    if not ids or len(ids) != len(set(ids)):
        raise ValueError("Assembly selection must contain distinct, nonempty IDs, one per line")
    return set(ids)


def import_dataset(
    dataset, outdir, phage_evidence, phage_assemblies=None, declare_all_phages=False, max_bytes=20 * 1024**3
):
    if not phage_evidence or not phage_evidence.strip():
        raise ValueError("Explicit phage-scope evidence is required")
    if (phage_assemblies is not None) == bool(declare_all_phages):
        raise ValueError("Select exactly one of an assembly ID list or declare-all-phages")
    chosen = selected_ids(phage_assemblies)
    out = Path(outdir).resolve()
    source = Path(dataset).resolve()
    if out.exists():
        raise ValueError("Choose a new import output directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    audit = []
    manifest = []
    seen = set()
    record_ids = set()
    with tempfile.TemporaryDirectory(prefix=out.name + ".import-", dir=out.parent) as tmp:
        stage = Path(tmp)
        inputs = stage / "source_inputs"
        inputs.mkdir()
        report_path = inputs / "assembly_data_report.jsonl"
        with Package(source, max_bytes) as package:
            if not package.copy(package.report, report_path):
                raise ValueError("Missing assembly metadata")
            metadata_hash = digest(report_path)
            with report_path.open(encoding="utf-8") as fh:
                for line, text in enumerate(fh, 1):
                    if not text.strip():
                        continue
                    try:
                        meta = json.loads(text)
                    except ValueError as exc:
                        raise ValueError(f"Invalid metadata JSON at line {line}") from exc
                    if not isinstance(meta, dict):
                        raise ValueError("Assembly metadata rows must be objects")
                    accession = meta.get("accession", "")
                    if not isinstance(accession, str) or not re.fullmatch(r"GC[AF]_[0-9]+\.[0-9]+", accession):
                        raise ValueError("Unsupported/missing assembly accession in metadata")
                    if accession in seen:
                        raise ValueError("Duplicate assembly accession in metadata: " + accession)
                    seen.add(accession)
                    info = meta.get("assemblyInfo", {})
                    if not isinstance(info, dict):
                        raise ValueError("assemblyInfo must be an object")
                    level = info.get("assemblyLevel", "unknown")
                    if not isinstance(level, str):
                        raise ValueError("assemblyLevel must be a string when present")
                    row = {
                        "assembly": accession,
                        "source_assembly_level": level,
                        "record_id": "",
                        "status": "",
                        "detail": "",
                    }
                    if chosen is not None and accession not in chosen:
                        row.update(
                            status="outside_declared_phage_scope", detail="Not selected; no phage identity inferred"
                        )
                    elif level != "Complete Genome":
                        row.update(
                            status="assembly_not_labelled_complete_genome",
                            detail="Not a biological assertion of incompleteness",
                        )
                    else:
                        rel = f"{accession}/genomic.gbff"
                        dest = inputs / rel
                        if not package.copy(rel, dest):
                            row.update(
                                status="missing_genbank", detail="Expected sibling assembly directory with genomic.gbff"
                            )
                        else:
                            try:
                                records = list(SeqIO.parse(dest, "genbank"))
                                if len(records) != 1:
                                    row.update(
                                        status="multi_or_zero_record_genbank_review",
                                        detail="Assembly label cannot establish completeness of each individual contig/segment",
                                    )
                                else:
                                    record = records[0]
                                    row["record_id"] = record.id
                                    if record.id in record_ids:
                                        raise ValueError("DUPLICATE_RECORD_ID:" + record.id)
                                    record_ids.add(record.id)
                                    evidence = f"{phage_evidence.strip()} | assembly={accession}; source assemblyLevel={level}; metadata_sha256={metadata_hash}; no independent taxonomy/completeness validation"
                                    manifest.append(
                                        {
                                            "genbank": "source_inputs/" + rel,
                                            "record_id": record.id,
                                            "is_phage": "yes",
                                            "completeness": "complete",
                                            "evidence": evidence,
                                        }
                                    )
                                    row.update(
                                        status="manifest_candidate",
                                        detail="Single-record GenBank; explicit phage-scope declaration",
                                    )
                            except (ValueError, TypeError) as exc:
                                if str(exc).startswith("DUPLICATE_RECORD_ID:"):
                                    raise ValueError(
                                        "Duplicate GenBank record IDs across selected assemblies; select one assembly per ID: "
                                        + str(exc).split(":", 1)[1]
                                    ) from exc
                                row.update(status="invalid_genbank", detail=str(exc))
                    audit.append(row)
        if not seen:
            raise ValueError("No assembly metadata records found")
        if chosen is not None and chosen - seen:
            raise ValueError("Selected assembly IDs absent from metadata: " + ", ".join(sorted(chosen - seen)))
        manifest_path = stage / "import_manifest.tsv"
        write_table(manifest_path, REQUIRED, manifest)
        bundle = stage / "database"
        built = build_database(manifest_path, bundle)
        with (bundle / "rejected_records.tsv").open(newline="", encoding="utf-8") as fh:
            rejected = {r["record_id"]: r["reason"] for r in csv.DictReader(fh, delimiter="\t")}
        for row in audit:
            if row["status"] == "manifest_candidate":
                if row["record_id"] in rejected:
                    row.update(status="record_rejected_by_database_builder", detail=rejected[row["record_id"]])
                else:
                    row["status"] = "accepted"
        shutil.move(str(inputs), bundle / "source_inputs")
        shutil.move(str(manifest_path), bundle / "import_manifest.tsv")
        if phage_assemblies is not None:
            shutil.copyfile(phage_assemblies, bundle / "phage_assembly_selection.txt")
        write_table(
            bundle / "import_audit.tsv", ["assembly", "source_assembly_level", "record_id", "status", "detail"], audit
        )
        files = [bundle / "import_manifest.tsv", bundle / "import_audit.tsv", *(bundle / "source_inputs").rglob("*")]
        if (bundle / "phage_assembly_selection.txt").exists():
            files.append(bundle / "phage_assembly_selection.txt")
        provenance = {p.relative_to(bundle).as_posix(): digest(p) for p in files if p.is_file()}
        summary = {
            "schema_version": 1,
            "software": "PhageVar",
            "version": __version__,
            "metadata_assemblies": len(seen),
            "declared_phage_assemblies": len(chosen) if chosen is not None else len(seen),
            "records_accepted": built["records_accepted"],
            "assembly_status_counts": dict(Counter(r["status"] for r in audit)),
            "phage_scope_evidence": phage_evidence.strip(),
            "phage_scope_mode": "explicit_selection" if chosen is not None else "declared_all",
            "source_archive_sha256": digest(source) if source.is_file() else None,
            "metadata_sha256": metadata_hash,
            "provenance_file_sha256": provenance,
            "limitations": [
                "Supports the assembly_data_report.jsonl plus assembly/genomic.gbff layout, not every NCBI download format.",
                "No network downloader, taxonomy classifier or biological completeness estimator.",
                "Only explicitly declared phage scope and Complete Genome single-record candidates are accepted.",
                "Multi-record genomes require manual handling; contigs are not labelled complete based on the assembly alone.",
                "Duplicate record IDs across assemblies are fatal; no annotation or assembly is silently preferred.",
            ],
        }
        write_json(bundle / "import_summary.json", summary)
        db_manifest = json.loads((bundle / "database_manifest.json").read_text())
        db_manifest["import_summary_sha256"] = digest(bundle / "import_summary.json")
        write_json(bundle / "database_manifest.json", db_manifest)
        bundle.rename(out)
    return summary
