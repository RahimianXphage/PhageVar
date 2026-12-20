"""Trace differing/unresolved CDS summaries to original events and features.

This is a reporting layer. It does not reannotate, select an alignment, or
infer protein homology from a character-by-character translation comparison.
"""

import csv
import json
from collections import Counter
from pathlib import Path

from Bio import SeqIO
from Bio.SeqFeature import ExactPosition

from . import __version__
from .boundaries import digest, write_json, write_table
from .comparison import _resolve


def _read(path, required=()):
    with Path(path).open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not set(required) <= set(reader.fieldnames or []):
            raise ValueError("Missing review source columns in " + Path(path).name)
        return list(reader)


def _first_difference(left, right):
    """Translation string index, including '*'; not a homologous AA coordinate."""
    for index, (a, b) in enumerate(zip(left, right), 1):
        if a != b:
            return index
    return min(len(left), len(right)) + 1 if len(left) != len(right) else ""


def _relation(event, feature):
    position = int(event["reference_position_1based"])
    parts = [(int(p.start), int(p.end)) for p in feature.location.parts]
    if event["class"] == "insertion":
        # An insertion is anchored after position bases, before position + 1.
        if any(start <= position - 1 and position < end for start, end in parts):
            return "inside_one_CDS_segment"
        return "CDS_or_join_boundary"
    start = position - 1
    end = start + len(event["ref"])
    # Overlapping parts can reuse bases; compute their union before counting.
    intervals = sorted((max(start, a), min(end, b)) for a, b in parts if max(start, a) < min(end, b))
    merged = []
    for a, b in intervals:
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    overlap = sum(b - a for a, b in merged)
    if overlap == 0:
        return "no_CDS_base_overlap"
    if overlap < end - start:
        return "spans_CDS_or_excluded_bases"
    return "within_CDS_bases"


CDS_FIELDS = [
    "sample",
    "feature_id",
    "comparison_status",
    "gene",
    "product",
    "strand",
    "location_0based_halfopen",
    "boundary_precision",
    "segments_1based_inclusive_json",
    "first_unequal_translation_index_1based",
    "left_translation_characters",
    "right_translation_characters",
    "left_status",
    "right_status",
    "left_term",
    "right_term",
    "left_coding_length_alt",
    "right_coding_length_alt",
    "left_net_frame_offset",
    "right_net_frame_offset",
    "left_event_count",
    "right_event_count",
    "left_boundary_event_count",
    "right_boundary_event_count",
    "left_variant_ids",
    "right_variant_ids",
    "review_note",
]
EVENT_FIELDS = [
    "sample",
    "feature_id",
    "side",
    "variant_id",
    "class",
    "reference_position_1based",
    "position_semantics",
    "reference_end_1based",
    "ref",
    "alt",
    "feature_relation",
    "normalized_position",
    "normalized_ref",
    "normalized_alt",
    "source_review_status",
]


def write_review(left, right, genbank, comparison, outdir):
    """Internal writer for a freshly validated comparison; verify source hashes."""
    left, right, comparison, outdir = map(Path, (left, right, comparison, outdir))
    compared = json.loads((comparison / "comparison_summary.json").read_text(encoding="utf-8"))
    data = {}
    for side, folder in [("left", left), ("right", right)]:
        for name, expected in compared["inputs"][side]["report_sha256"].items():
            if digest(_resolve(folder, name)) != expected:
                raise ValueError("Review source changed after comparison: " + side + "/" + name)
        manifest = json.loads(_resolve(folder, "run_manifest.json").read_text(encoding="utf-8"))
        if digest(genbank) != manifest["inputs"]["genbank"]["sha256"]:
            raise ValueError("Review requires the exact analyzed GenBank file")
        data[side] = {
            "raw": {
                r["variant_id"]: r
                for r in _read(
                    _resolve(folder, "variants.tsv"),
                    ["variant_id", "sample", "class", "reference_position_1based", "ref", "alt"],
                )
            },
            "normalized": {
                r["variant_id"]: r
                for r in _read(
                    _resolve(folder, "normalized_variants.tsv"),
                    ["variant_id", "normalized_position", "normalized_ref", "normalized_alt", "review_status"],
                )
            },
            "cds": {
                (r["sample"], r["feature_id"]): r
                for r in _read(
                    _resolve(folder, "consequences.tsv"),
                    ["sample", "feature_id", "variant_ids", "coding_length_alt", "net_frame_offset"],
                )
            },
        }
    records = list(SeqIO.parse(genbank, "genbank"))
    if len(records) != 1:
        raise ValueError("Review requires a single-record GenBank")
    features = {}
    for index, feature in enumerate(f for f in records[0].features if f.type == "CDS"):
        fid = feature.qualifiers.get("locus_tag", [f"CDS_{index + 1}"])[0]
        if fid in features:
            raise ValueError("Review requires unique CDS identifiers")
        features[fid] = feature
    rows, events = [], []
    for entry in _read(comparison / "CDS_comparison.tsv"):
        status = entry["comparison_status"]
        if status == "same_protein_and_terms":
            continue
        sample, fid = entry["sample"], entry["feature_id"]
        if fid not in features:
            raise ValueError("Comparison feature absent from GenBank: " + fid)
        feature = features[fid]
        row = dict.fromkeys(CDS_FIELDS, "")
        row.update(
            sample=sample,
            feature_id=fid,
            comparison_status=status,
            gene=feature.qualifiers.get("gene", [fid])[0],
            product=feature.qualifiers.get("product", [""])[0],
            strand=feature.location.strand,
            location_0based_halfopen=str(feature.location),
            boundary_precision="exact"
            if all(
                isinstance(p.start, ExactPosition) and isinstance(p.end, ExactPosition) for p in feature.location.parts
            )
            else "fuzzy",
            segments_1based_inclusive_json=json.dumps(
                [{"start": int(p.start) + 1, "end": int(p.end), "strand": p.strand} for p in feature.location.parts],
                separators=(",", ":"),
            ),
        )
        resolved = entry["left_status"] == entry["right_status"] == "evaluated"
        if resolved:
            row["first_unequal_translation_index_1based"] = _first_difference(
                entry["left_protein"], entry["right_protein"]
            )
            row["left_translation_characters"] = len(entry["left_protein"])
            row["right_translation_characters"] = len(entry["right_protein"])
        for side in ["left", "right"]:
            summary = data[side]["cds"].get((sample, fid))
            row[side + "_status"] = entry[side + "_status"]
            row[side + "_term"] = entry[side + "_term"]
            if summary is None:
                # Absence is not an unchanged gene or a predicted baseline protein.
                continue
            for key in ["coding_length_alt", "net_frame_offset", "variant_ids"]:
                row[side + "_" + key] = summary[key]
            ids = [v for v in summary["variant_ids"].split(",") if v]
            row[side + "_event_count"] = len(ids)
            boundary = 0
            for vid in ids:
                event = data[side]["raw"].get(vid)
                if event is None or event["sample"] != sample:
                    raise ValueError("CDS event ID/sample does not match original event table")
                normalized = data[side]["normalized"][vid]
                relation = _relation(event, feature)
                boundary += relation in {"CDS_or_join_boundary", "spans_CDS_or_excluded_bases"}
                insertion = event["class"] == "insertion"
                events.append(
                    {
                        "sample": sample,
                        "feature_id": fid,
                        "side": side,
                        "variant_id": vid,
                        "class": event["class"],
                        "reference_position_1based": event["reference_position_1based"],
                        "position_semantics": "after_reference_base" if insertion else "first_changed_reference_base",
                        "reference_end_1based": ""
                        if insertion
                        else int(event["reference_position_1based"]) + len(event["ref"]) - 1,
                        "ref": event["ref"],
                        "alt": event["alt"],
                        "feature_relation": relation,
                        "normalized_position": normalized["normalized_position"],
                        "normalized_ref": normalized["normalized_ref"],
                        "normalized_alt": normalized["normalized_alt"],
                        "source_review_status": normalized["review_status"],
                    }
                )
            row[side + "_boundary_event_count"] = boundary
        row["review_note"] = (
            "Unresolved source interpretation retained; no protein difference is inferred."
            if status == "unresolved_in_one_or_both_runs"
            else "CDS summary missing in one run; no baseline protein is invented."
            if status == "CDS_summary_presence_disagreement"
            else "Compare original event placement and local homology; neither run is selected as truth."
        )
        rows.append(row)
    outdir.mkdir(parents=True, exist_ok=True)
    write_table(outdir / "CDS_review.tsv", CDS_FIELDS, rows)
    write_table(outdir / "CDS_event_review.tsv", EVENT_FIELDS, events)
    summary = {
        "software": "PhageVar",
        "version": __version__,
        "review_rows": len(rows),
        "comparison_status_counts": dict(Counter(r["comparison_status"] for r in rows)),
        "samples": sorted({r["sample"] for r in rows}),
        "event_feature_rows": len(events),
        "genbank_sha256": digest(genbank),
        "comparison_summary_sha256": digest(comparison / "comparison_summary.json"),
        "CDS_comparison_sha256": digest(comparison / "CDS_comparison.tsv"),
        "coordinate_policy": "Raw events and GenBank reference coordinates; insertions anchored after the named base, with anchor 0 before the first base. Segment JSON is 1-based inclusive, in biological part order; numeric bounds for fuzzy locations are descriptive, not exact.",
        "limitations": [
            "Reporting only; no calls, consequences or annotations are modified.",
            "Translation character counts and first unequal index include stop symbols; no amino-acid alignment or homology is inferred.",
            "One event affecting several reviewed features appears several times; event-feature rows are not mutation counts.",
            "Review rows include every differing or unresolved CDS summary, not all annotation issues or every aligned region.",
            "Deletion boundary relations use supplied feature segments, not an inference about true gene boundaries.",
        ],
    }
    write_json(outdir / "review_summary.json", summary)
    return summary


def review_runs(left, right, left_msa, right_msa, genbank, outdir, local_anchors=False, local_flank=500):
    """Revalidate alignments and runs before producing a standalone review."""
    if local_flank < 0:
        raise ValueError("Local flank must be nonnegative")
    from .alignment import _output
    from .comparison import compare_runs

    with _output(outdir) as output:
        compare_runs(left, right, left_msa, right_msa, output / "comparison")
        summary = write_review(left, right, genbank, output / "comparison", output)
        from .mapping_stability import write_mapping_review

        write_mapping_review(left_msa, right_msa, genbank, output / "comparison", output, summary)
        if local_anchors:
            from .local_support import from_review

            compared = json.loads((output / "comparison/comparison_summary.json").read_text(encoding="utf-8"))
            summary["local_anchor_audit"] = from_review(
                left_msa, right_msa, genbank, compared["reference_id"], output, output / "local_anchors", local_flank
            )
            write_json(output / "review_summary.json", summary)
    return summary
