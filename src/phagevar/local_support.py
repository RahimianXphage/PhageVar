"""Descriptive local anchor audit of two alignments of identical genomes.

No alignment, gene model, variant, or biological interpretation is changed.
Overlapping exact seeds are dependent observations, not independent evidence.
"""

import csv
import hashlib
import json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from Bio import AlignIO, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from . import __version__


def index_words(sequence, k):
    words = defaultdict(list)
    for start in range(len(sequence) - k + 1):
        word = sequence[start : start + k]
        if set(word) <= set("ACGT"):
            words[word].append(start)
    return words


def mapping(reference, query):
    if len(reference) != len(query):
        raise ValueError("Unequal aligned lengths")
    positions = []
    qi = 0
    for a, b in zip(reference, query):
        if a != "-":
            positions.append(qi if b != "-" else None)
        if b != "-":
            qi += 1
    return positions


def _placed(mapping_, r, q, k):
    return len(mapping_) >= r + k and all(mapping_[r + i] == q + i for i in range(k))


_cached_words = lru_cache(maxsize=8)(index_words)
_cached_mapping = lru_cache(maxsize=8)(mapping)


def region_metrics(reference, query, left_ref, left_query, right_ref, right_query, start, end, k=21, flank=500):
    # Public interval convention: 1-based inclusive. Internal: zero-based half-open.
    if not 1 <= start <= end <= len(reference) or k < 1 or flank < 0:
        raise ValueError("Invalid region, k-mer length or flank")
    if any(set(seq) - set("ACGTRYSWKMBDHVN") for seq in [reference, query]):
        raise ValueError("Only IUPAC DNA is supported")
    for a, b in [(left_ref, left_query), (right_ref, right_query)]:
        if a.replace("-", "") != reference or b.replace("-", "") != query:
            raise ValueError("Aligned sequence does not match the stated literal genome")
    start0, end0 = start - 1, end
    low, high = max(0, start0 - flank), min(len(reference), end0 + flank)
    lm, rm = _cached_mapping(left_ref, left_query), _cached_mapping(right_ref, right_query)
    ri, qi = _cached_words(reference, k), _cached_words(query, k)
    forward = []
    reverse = []
    exclusive = []
    for word, locations in ri.items():
        if len(locations) != 1:
            continue
        r = locations[0]
        if not low <= r or r + k > high:
            continue
        rev = str(Seq(word).reverse_complement())
        if len(qi.get(word, [])) == 1:
            q = qi[word][0]
            forward.append((r, q))
            # Exclude words duplicated on the opposite strand in either genome.
            if rev not in ri and rev not in qi:
                exclusive.append((r, q))
        if len(qi.get(rev, [])) == 1:
            reverse.append((r, qi[rev][0]))
    stable = [(r, q) for r, q in exclusive if _placed(lm, r, q, k) and _placed(rm, r, q, k)]
    left = [(r, q) for r, q in stable if r + k <= start0]
    right = [(r, q) for r, q in stable if r >= end0]
    la = max(left, default=None)
    ra = min(right, default=None)
    bracket = bool(la and ra and la[1] + k <= ra[1])
    focus = [(r, q) for r, q in exclusive if start0 <= r and r + k <= end0]
    covered = set(i for r, q in focus for i in range(r, r + k))
    result = {
        "region_start_1based": start,
        "region_end_1based": end,
        "k": k,
        "flank_bp": flank,
        "window_start_1based": low + 1,
        "window_end_1based": high,
        "window_forward_unique_per_orientation_seeds": len(forward),
        "window_reverse_unique_per_orientation_seeds": len(reverse),
        "focus_orientation_exclusive_forward_seeds": len(focus),
        "focus_exact_seed_reference_coverage_fraction": len(covered) / (end0 - start0),
        "focus_seeds_placed_by_left": sum(_placed(lm, r, q, k) for r, q in focus),
        "focus_seeds_placed_by_right": sum(_placed(rm, r, q, k) for r, q in focus),
        "focus_reference_bases": end0 - start0,
        "focus_same_query_base_both_mapped": sum(lm[i] is not None and lm[i] == rm[i] for i in range(start0, end0)),
        "focus_both_deleted_reference_bases": sum(lm[i] is None and rm[i] is None for i in range(start0, end0)),
        "focus_different_mapping_or_gap": sum(lm[i] != rm[i] for i in range(start0, end0)),
        "stable_left_anchor_reference_start_1based": la[0] + 1 if la else "",
        "stable_left_anchor_query_start_1based": la[1] + 1 if la else "",
        "stable_right_anchor_reference_start_1based": ra[0] + 1 if ra else "",
        "stable_right_anchor_query_start_1based": ra[1] + 1 if ra else "",
        "ordered_shared_flanking_anchors": bracket,
        "reference_between_anchors_bp": ra[0] - (la[0] + k) if bracket else "",
        "query_between_anchors_bp": ra[1] - (la[1] + k) if bracket else "",
        "anchor_status": "ordered_shared_flanks_found" if bracket else "insufficient_shared_flank_evidence",
    }
    for label, a, b in [("left", left_ref, left_query), ("right", right_ref, right_query)]:
        pos = -1
        paired = matches = deleted = inserted = 0
        for x, y in zip(a, b):
            if x != "-":
                pos += 1
            if start0 <= pos < end0:
                if x in "ACGT" and y in "ACGT":
                    paired += 1
                    matches += x == y
                if x != "-" and y == "-":
                    deleted += 1
                # Insertions after the last focus base are included in window metrics.
                if x == "-" and y != "-":
                    inserted += 1
        result[label + "_paired_ACGT_columns"] = paired
        result[label + "_matching_ACGT_columns"] = matches
        result[label + "_paired_identity_fraction"] = matches / paired if paired else ""
        result[label + "_deleted_reference_bases"] = deleted
        result[label + "_inserted_query_bases_after_focus_anchors"] = inserted
    anchor_rows = [
        {
            "reference_start_1based": r + 1,
            "query_start_1based": q + 1,
            "k": k,
            "in_focus": start0 <= r and r + k <= end0,
            "left_places_seed": _placed(lm, r, q, k),
            "right_places_seed": _placed(rm, r, q, k),
        }
        for r, q in sorted(exclusive)
    ]
    return result, anchor_rows


def window_columns(aligned_reference, low, high):
    """Zero-based half-open reference bases plus insertions anchored after them."""
    length = len(aligned_reference.replace("-", ""))
    if not 0 <= low < high <= length:
        raise ValueError("Invalid window bounds")
    position = -1
    columns = []
    for index, base in enumerate(aligned_reference):
        if base != "-":
            position += 1
        if low <= position < high or (position == -1 and low == 0):
            columns.append(index)
    return columns


def export_windows(out, left, right, reference_id, regions, metrics):
    folder = out / "windows"
    folder.mkdir()
    manifest = []
    for number, region in enumerate(regions, 1):
        sample = region["sample"]
        label = region["region"]
        relevant = [
            r
            for r in metrics
            if r["sample"] == sample
            and r["region"] == label
            and r["region_start_1based"] == int(region["start"])
            and r["region_end_1based"] == int(region["end"])
        ]
        first = relevant[0]
        low = first["window_start_1based"] - 1
        high = first["window_end_1based"]
        for model, aligned in [("A", left), ("B", right)]:
            columns = window_columns(aligned[reference_id], low, high)
            records = []
            for rid in [reference_id, sample]:
                text = "".join(aligned[rid][i] for i in columns)
                records.append(SeqRecord(Seq(text), id=rid, description="unaltered source alignment columns"))
            name = f"region_{number:03d}_{model}.fasta"
            SeqIO.write(records, folder / name, "fasta")
            before = sum(x != "-" for x in aligned[sample][: columns[0]])
            consumed = sum(aligned[sample][i] != "-" for i in columns)
            manifest.append(
                {
                    "sample": sample,
                    "region": label,
                    "file": "windows/" + name,
                    "kind": "source_aligned_window",
                    "model": model,
                    "k": "",
                    "reference_start_1based": low + 1,
                    "reference_end_1based": high,
                    "query_start_1based": before + 1 if consumed else "",
                    "query_end_1based": before + consumed if consumed else "",
                    "source_column_start_1based": columns[0] + 1,
                    "source_column_end_1based": columns[-1] + 1,
                }
            )
        for row in relevant:
            if not row["ordered_shared_flanking_anchors"]:
                continue
            # Exclude the anchor words themselves. These strings are NOT an MSA.
            rlow = row["stable_left_anchor_reference_start_1based"] - 1 + row["k"]
            rhigh = row["stable_right_anchor_reference_start_1based"] - 1
            qlow = row["stable_left_anchor_query_start_1based"] - 1 + row["k"]
            qhigh = row["stable_right_anchor_query_start_1based"] - 1
            name = f"region_{number:03d}_k{row['k']}_unaligned_bracket.fasta"
            ref = left[reference_id].replace("-", "")
            query = left[sample].replace("-", "")
            SeqIO.write(
                [
                    SeqRecord(
                        Seq(ref[rlow:rhigh]),
                        id=reference_id,
                        description="literal reference interval between shared anchors; unaligned",
                    ),
                    SeqRecord(
                        Seq(query[qlow:qhigh]),
                        id=sample,
                        description="literal query interval between shared anchors; unaligned",
                    ),
                ],
                folder / name,
                "fasta",
            )
            manifest.append(
                {
                    "sample": sample,
                    "region": label,
                    "file": "windows/" + name,
                    "kind": "unaligned_between_shared_anchors",
                    "model": "both",
                    "k": row["k"],
                    "reference_start_1based": rlow + 1,
                    "reference_end_1based": rhigh,
                    "query_start_1based": qlow + 1 if qhigh > qlow else "",
                    "query_end_1based": qhigh if qhigh > qlow else "",
                    "source_column_start_1based": "",
                    "source_column_end_1based": "",
                }
            )
    fields = (
        list(manifest[0])
        if manifest
        else [
            "sample",
            "region",
            "file",
            "kind",
            "model",
            "k",
            "reference_start_1based",
            "reference_end_1based",
            "query_start_1based",
            "query_end_1based",
            "source_column_start_1based",
            "source_column_end_1based",
        ]
    )
    with (out / "window_manifest.tsv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest)
    return len(manifest)


def _load(path):
    rows = list(AlignIO.read(path, "fasta"))
    if len({r.id for r in rows}) != len(rows) or len(rows) < 2:
        raise ValueError("At least two unique sequence IDs are required")
    result = {r.id: str(r.seq).upper() for r in rows}
    if any(set(s) - set("ACGTRYSWKMBDHVN-") for s in result.values()):
        raise ValueError("Unsupported MSA characters")
    return result


def _audit_unstaged(left_msa, right_msa, genbank, reference_id, regions, outdir, ks=(21, 31), flank=500):
    left, right = _load(left_msa), _load(right_msa)
    ungap = lambda d: {k: v.replace("-", "") for k, v in d.items()}
    if ungap(left) != ungap(right):
        raise ValueError("Identical IDs and literal ungapped genomes are required")
    records = list(SeqIO.parse(genbank, "genbank"))
    if (
        len(records) != 1
        or reference_id not in left
        or str(records[0].seq).upper() != left[reference_id].replace("-", "")
    ):
        raise ValueError("Exact selected reference/GenBank match required")
    out = Path(outdir)
    if not ks or len(set(ks)) != len(ks):
        raise ValueError("At least one distinct k value is required")
    if len({(r["sample"], r["region"]) for r in regions}) != len(regions):
        raise ValueError("Sample/region labels must be unique")
    rows = []
    anchors = []
    lr, rr = left[reference_id], right[reference_id]
    reference = lr.replace("-", "")
    for region in regions:
        sample = region["sample"]
        label = region["region"]
        if sample not in left or sample == reference_id:
            raise ValueError("Unknown query sample: " + sample)
        for k in ks:
            row, detail = region_metrics(
                reference,
                left[sample].replace("-", ""),
                lr,
                left[sample],
                rr,
                right[sample],
                int(region["start"]),
                int(region["end"]),
                k,
                flank,
            )
            rows.append({"sample": sample, "region": label, **row})
            anchors.extend({"sample": sample, "region": label, **r} for r in detail)
    if not rows:
        raise ValueError("At least one region is required")
    out.mkdir(parents=True, exist_ok=True)
    for name, data in [("local_metrics.tsv", rows), ("exact_anchors.tsv", anchors)]:
        with (out / name).open("w", newline="", encoding="utf-8") as f:
            fields = (
                list(data[0]) if data else ["sample", "region", "reference_start_1based", "query_start_1based", "k"]
            )
            writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            writer.writerows(data)
    window_count = export_windows(out, left, right, reference_id, regions, rows)
    sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
    summary = {
        "software": "PhageVar",
        "version": __version__,
        "status": "descriptive_review_only",
        "schema_version": 1,
        "regions": len(regions),
        "metric_rows": len(rows),
        "k_values": list(ks),
        "flank_bp": flank,
        "reference_id": reference_id,
        "exported_windows": window_count,
        "inputs": {n: sha(p) for n, p in [("left_msa", left_msa), ("right_msa", right_msa), ("genbank", genbank)]},
        "limitations": [
            "Exact seed counts overlap and are dependent, not independent biological evidence or calibrated quality scores.",
            "Shared ordered flanks constrain a local interval; they do not establish interior homology or a gene boundary.",
            "Reverse-oriented seed counts are descriptive and do not establish or exclude an inversion.",
            "Lack of exact seeds can reflect divergence, repeats, ambiguity or absence; it is not proof of gene deletion.",
            "Paired identity denominators vary with gap placement; a higher percentage does not select a better alignment.",
            "Both MSAs are retained; no alignment, variant, feature or protein prediction was changed.",
            "Window FASTAs preserve original columns; bracket FASTAs are unaligned literal intervals, not a proposed new alignment.",
        ],
    }
    (out / "audit_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def audit(left_msa, right_msa, genbank, reference_id, regions, outdir, ks=(21, 31), flank=500):
    """Publish a complete local audit, preserving existing results on errors."""
    from .alignment import _output

    with _output(outdir) as output:
        report = _audit_unstaged(left_msa, right_msa, genbank, reference_id, regions, output, ks, flank)
        with (output / "regions.tsv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=["sample", "region", "start", "end"], delimiter="\t")
            writer.writeheader()
            writer.writerows({k: r[k] for k in writer.fieldnames} for r in regions)
    return report


def from_review(left_msa, right_msa, genbank, reference_id, review_dir, outdir, flank=500):
    """Audit each exact CDS part in the review list; never bridge joined parts."""
    from .alignment import _output
    from .boundaries import write_json, write_table
    from .review import _read

    if flank < 0:
        raise ValueError("Local flank must be nonnegative")
    entries = _read(
        Path(review_dir) / "CDS_review.tsv",
        ["sample", "feature_id", "boundary_precision", "segments_1based_inclusive_json"],
    )
    regions = []
    skipped = []
    for row in entries:
        if row["boundary_precision"] != "exact":
            skipped.append({"sample": row["sample"], "feature_id": row["feature_id"], "reason": "fuzzy_feature_bounds"})
            continue
        for index, part in enumerate(json.loads(row["segments_1based_inclusive_json"]), 1):
            if int(part["start"]) > int(part["end"]):
                skipped.append({"sample": row["sample"], "feature_id": row["feature_id"], "reason": "empty_CDS_part"})
                continue
            regions.append(
                {
                    "sample": row["sample"],
                    "region": row["feature_id"] + "::part_" + str(index),
                    "start": int(part["start"]),
                    "end": int(part["end"]),
                }
            )
    with _output(outdir) as output:
        if regions:
            report = _audit_unstaged(left_msa, right_msa, genbank, reference_id, regions, output, flank=flank)
        else:
            report = {
                "software": "PhageVar",
                "version": __version__,
                "status": "no_eligible_review_regions",
                "regions": 0,
                "metric_rows": 0,
                "reference_id": reference_id,
                "flank_bp": flank,
                "limitations": [
                    "No eligible exact-bound CDS part was available; this is not a statement that all alignments or annotations are correct."
                ],
            }
        write_table(output / "regions.tsv", ["sample", "region", "start", "end"], regions)
        write_table(output / "skipped_regions.tsv", ["sample", "feature_id", "reason"], skipped)
        report["region_selection"] = (
            "Each exact-bound CDS part from differing or unresolved review rows; parts are not merged"
        )
        report["source_CDS_review_sha256"] = hashlib.sha256(
            (Path(review_dir) / "CDS_review.tsv").read_bytes()
        ).hexdigest()
        report["skipped_feature_rows"] = len(skipped)
        report["source_interpretations_unchanged"] = True
        write_json(output / "audit_summary.json", report)
    return report
