"""Portable checksums for completed analyze outputs, not biological validation."""

import hashlib
import json
import re
from pathlib import Path

from . import __version__

INVENTORY = "result_checksums.json"
BASE_FILES = frozenset(
    [
        "msa_qc.json",
        "msa_qc.tsv",
        "normalized_variants.tsv",
        "normalization_summary.json",
        "haplotype_audit.tsv",
        "haplotype_summary.json",
        "boundary_audit.json",
        "extraction_matches.tsv",
        "boundary_variant_review.tsv",
        "annotation_checks.tsv",
        "variants.tsv",
        "variable_sites.tsv",
        "consequences.tsv",
        "variant_effects.tsv",
        "joint_codon_effects.tsv",
        "coordinate_map.tsv",
        "counts.json",
        "run_manifest.json",
        "run_summary.json",
        "run_summary.md",
        "sample_summary.tsv",
        "CDS_translation_audit.tsv",
        "report.html",
    ]
)
TREE_FILES = frozenset(["tree_site_patterns.tsv", "tree_summary.json", "tree_used.nexus", "tree_splits.tsv"])
OPTIONAL_PRF_FILES = frozenset(["prf_audit.json", "prf_sites.tsv"])
TOP_LEVEL_CLEAN = frozenset(
    ["report.html", "run_summary.md", "variants.tsv", "variant_effects.tsv", "consequences.tsv"]
)


def _digest(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _expected(manifest):
    if not isinstance(manifest, dict) or manifest.get("software") != "PhageVar":
        raise ValueError("Not a PhageVar analysis manifest")
    names = set(BASE_FILES)
    if "optional_tree" in manifest:
        names |= TREE_FILES
    if manifest.get("prf_audit_files"):
        names |= OPTIONAL_PRF_FILES
    if manifest.get("output_layout") == "clean":
        return frozenset(n if n in TOP_LEVEL_CLEAN else f"details/{n}" for n in names)
    return frozenset(names)


def write_inventory(run):
    """Called only after a successful analyze and its readable reports finish."""
    run = Path(run)
    manifest_path = run / "details" / "run_manifest.json"
    if not manifest_path.exists():
        manifest_path = run / "run_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    files = []
    for name in sorted(_expected(manifest)):
        path = run / name
        if path.is_symlink() or not path.is_file():
            raise ValueError(f"Cannot inventory non-regular analysis output: {name}")
        files.append({"path": name, "size_bytes": path.stat().st_size, "sha256": _digest(path)})
    inventory = {
        "schema": "phagevar.analysis-checksums.v1",
        "software": "PhageVar",
        "version": __version__,
        "scope": "completed analyze outputs only",
        "meaning": "Integrity only; not authenticity or biological accuracy",
        "files": files,
    }
    with (run / INVENTORY).open("x", encoding="utf-8") as stream:
        stream.write(json.dumps(inventory, indent=2) + "\n")
    return inventory


def _allowed_paths():
    all_names = BASE_FILES | TREE_FILES | OPTIONAL_PRF_FILES
    return all_names | frozenset(f"details/{n}" for n in all_names)


def verify_run(run):
    """Read-only check; relative flat paths make the bundle relocatable."""
    run = Path(run)
    report = {
        "status": "failed",
        "verified_files": 0,
        "problems": [],
        "untracked_entries": [],
        "meaning": "Integrity only; not authenticity or biological accuracy",
    }
    inventory_path = run / INVENTORY
    if not inventory_path.exists() and not inventory_path.is_symlink():
        report.update(status="unsealed", problems=["No result_checksums.json; older or incomplete run is not verified"])
        return report
    try:
        if inventory_path.is_symlink() or not inventory_path.is_file():
            raise ValueError("Inventory must be a regular file, not a symlink")
        inventory = json.loads(inventory_path.read_text(encoding="utf-8"))
        if not isinstance(inventory, dict) or inventory.get("schema") != "phagevar.analysis-checksums.v1":
            raise ValueError("Unsupported checksum inventory schema")
        entries = inventory.get("files")
        if not isinstance(entries, list) or not entries:
            raise ValueError("Inventory files must be a nonempty list")
        names = set()
        for item in entries:
            if not isinstance(item, dict):
                raise ValueError("Invalid inventory entry")
            name = item.get("path")
            if not isinstance(name, str) or name not in _allowed_paths() or name in names:
                raise ValueError("Unexpected, unsafe or duplicate inventory path")
            names.add(name)
            if (
                type(item.get("size_bytes")) is not int
                or item["size_bytes"] < 0
                or not isinstance(item.get("sha256"), str)
                or not re.fullmatch("[0-9a-f]{64}", item["sha256"])
            ):
                raise ValueError(f"Invalid checksum metadata: {name}")
        for item in entries:
            name = item["path"]
            path = run / name
            if path.is_symlink() or not path.is_file():
                report["problems"].append(f"Missing or non-regular output: {name}")
            elif path.stat().st_size != item["size_bytes"] or _digest(path) != item["sha256"]:
                report["problems"].append(f"Changed output: {name}")
            else:
                report["verified_files"] += 1
        expected = set()
        if not report["problems"]:
            manifest_path = run / "details" / "run_manifest.json"
            if not manifest_path.exists():
                manifest_path = run / "run_manifest.json"
            expected = _expected(json.loads(manifest_path.read_text(encoding="utf-8")))
            if names != expected:
                raise ValueError("Inventory does not cover the required analysis outputs")
        top_untracked = [
            p.name
            for p in run.iterdir()
            if p.name not in names | {INVENTORY} and not (p.name == "details" and p.is_dir())
        ]
        details_dir = run / "details"
        if details_dir.is_dir():
            top_untracked.extend(f"details/{p.name}" for p in details_dir.iterdir() if f"details/{p.name}" not in names)
        report["untracked_entries"] = sorted(top_untracked)
        if not report["problems"]:
            report["status"] = "verified"
    except (ValueError, OSError, UnicodeError) as exc:
        report["problems"].append(str(exc))
    return report
