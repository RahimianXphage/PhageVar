"""Non-mutating MSA preflight; exact-seed diagnostics are conservative heuristics.

All input MSAs are checked. No algorithm here certifies homology, genome
circularity, biological indels or absence of rearrangements. No auto-correction.
"""

import csv
import json
import math
from pathlib import Path
from statistics import median

from Bio.Seq import Seq

PARAMETERS = {
    "kmer_length": 15,
    "minimum_unique_seed_matches": 50,
    "minimum_reference_seed_coverage": 0.20,
    "dominant_orientation_fraction": 0.90,
    "minimum_MSA_placement_fraction": 0.80,
    "maximum_aligned_anchor_fraction_for_block": 0.10,
    "minimum_end_anchor_count": 20,
    "maximum_circular_offset_dispersion_fraction": 0.03,
    "minimum_shift_fraction": 0.05,
}


def unique_words(seq, k=15):
    seen = {}
    duplicates = set()
    for i in range(len(seq) - k + 1):
        word = seq[i : i + k]
        if any(b not in "ACGT" for b in word):
            continue
        if word in seen:
            duplicates.add(word)
        else:
            seen[word] = i
    return {w: i for w, i in seen.items() if w not in duplicates}


def seed_coverage(anchors, length, k):
    covered = bytearray(length)
    for x, y in anchors:
        covered[x : x + k] = b"\1" * k
    return sum(covered) / length if length else 0


def compare(refaligned, samplealigned):
    p = PARAMETERS
    k = p["kmer_length"]
    ref = refaligned.replace("-", "")
    sample = samplealigned.replace("-", "")
    known = [(a, b) for a, b in zip(refaligned, samplealigned) if a in "ACGT" and b in "ACGT"]
    identity = sum(a == b for a, b in known) / len(known) if known else None
    a = unique_words(ref, k)
    plus = unique_words(sample, k)
    minus = unique_words(str(Seq(sample).reverse_complement()), k)
    forward = sorted((a[w], plus[w]) for w in a.keys() & plus.keys())
    reverse = sorted((a[w], minus[w]) for w in a.keys() & minus.keys())
    nplus, nminus = len(forward), len(reverse)
    orientation = "reverse" if nminus > nplus else "forward"
    best = reverse if orientation == "reverse" else forward
    coverage = seed_coverage(best, len(ref), k)
    ratio = max(nplus, nminus) / (nplus + nminus) if nplus + nminus else 0
    strong = (
        len(best) >= p["minimum_unique_seed_matches"]
        and coverage >= p["minimum_reference_seed_coverage"]
        and ratio >= p["dominant_orientation_fraction"]
    )
    flags = []
    blocking = []
    if strong and orientation == "reverse":
        flags.append("suspect_reverse_orientation")
        blocking.append("suspect_reverse_orientation")
    if not strong:
        flags.append("insufficient_unique_seed_evidence")
    if identity is not None and identity < 0.70:
        flags.append("low_current_MSA_identity")
    qlen = len(sample)
    shift = None
    dispersion = None
    candidate_shift = False
    if strong and best and qlen:
        # Circular-coordinate concentration is a diagnostic model, not a topology claim.
        offsets = [(y - x) % qlen for x, y in best]
        angles = [2 * math.pi * o / qlen for o in offsets]
        center = (
            (math.atan2(sum(math.sin(a) for a in angles), sum(math.cos(a) for a in angles)) % (2 * math.pi))
            * qlen
            / (2 * math.pi)
        )
        deviations = [min(abs(o - center), qlen - abs(o - center)) for o in offsets]
        dispersion = median(deviations) / qlen
        shift = round(center) % qlen
        early = [y for x, y in best if x < len(ref) * 0.10]
        late = [y for x, y in best if x > len(ref) * 0.90]
        substantial = min(shift, qlen - shift) >= qlen * p["minimum_shift_fraction"]
        candidate_shift = (
            substantial
            and dispersion <= p["maximum_circular_offset_dispersion_fraction"]
            and len(early) >= p["minimum_end_anchor_count"]
            and len(late) >= p["minimum_end_anchor_count"]
            and median(early) > median(late)
        )
        if candidate_shift:
            flags.append("possible_start_shift_or_rearrangement")
    colocated = None
    if len(forward) >= p["minimum_unique_seed_matches"]:
        colref = [i for i, b in enumerate(refaligned) if b != "-"]
        cols = [i for i, b in enumerate(samplealigned) if b != "-"]
        colocated = sum(colref[x] == cols[y] for x, y in forward) / len(forward)
        if strong and orientation == "forward" and colocated < p["minimum_MSA_placement_fraction"]:
            flags.append("MSA_anchor_misplacement")
            if colocated < p["maximum_aligned_anchor_fraction_for_block"]:
                blocking.append("MSA_anchor_misplacement")
    return dict(
        comparable_ACGT_columns=len(known),
        current_MSA_identity_percent=100 * identity if identity is not None else None,
        forward_unique_15mer_matches=nplus,
        reverse_unique_15mer_matches=nminus,
        dominant_orientation=orientation if strong else "inconclusive",
        dominant_orientation_seed_fraction=ratio,
        dominant_orientation_reference_seed_coverage=coverage,
        forward_seed_start_MSA_colocation_fraction=colocated,
        candidate_cyclic_offset_in_dominant_orientation=shift,
        circular_offset_median_deviation_fraction=dispersion,
        possible_start_shift=candidate_shift,
        flags=flags,
        blocking_flags=blocking,
    )


def assess(records, reference_id):
    if len(records) < 2 or not records[0] or len({len(r) for r in records}) != 1:
        raise ValueError("QC requires at least two nonempty, equally aligned sequences")
    ids = [r.id for r in records]
    if len(set(ids)) != len(ids):
        raise ValueError("MSA identifiers must be unique")
    if reference_id not in ids:
        raise ValueError("QC reference ID not found in MSA")
    if any(set(str(r.seq).upper()) - set("ACGTRYSWKMBDHVN-") for r in records):
        raise ValueError("Unsupported MSA characters")
    seqs = {r.id: str(r.seq).upper() for r in records}
    ref = seqs[reference_id]
    comparisons = []
    for name, sample in seqs.items():
        if name == reference_id:
            continue
        row = compare(ref, sample)
        row["sample"] = name
        comparisons.append(row)
    inventory = []
    for name, s in seqs.items():
        inventory.append(
            dict(
                sample=name,
                alignment_columns=len(s),
                ungapped_bases=len(s.replace("-", "")),
                gap_fraction=s.count("-") / len(s),
                ambiguous_bases=sum(b not in "ACGT-" for b in s),
            )
        )
    blocked = any(r["blocking_flags"] for r in comparisons)
    warnings = any(r["flags"] for r in comparisons) or any(
        r["ambiguous_bases"] or r["gap_fraction"] > 0.20 for r in inventory
    )
    return dict(
        status="blocked" if blocked else "review_required" if warnings else "no_strong_problem_detected",
        reference_id=reference_id,
        sequence_inventory=inventory,
        reference_comparisons=comparisons,
        all_gap_columns=sum(all(s[i] == "-" for s in seqs.values()) for i in range(len(ref))),
        parameters=PARAMETERS,
        limitations=[
            "Heuristic seed thresholds are not universally calibrated sensitivity/specificity estimates.",
            "No detection guarantee: distant, short, repetitive or rearranged genomes can be inconclusive.",
            "Non-reference pairs are not exhaustively tested in this scalable preflight; every sample is compared with reference.",
            "Circular offsets are diagnostic hypotheses, not evidence of physical circularity or permission to rotate linear genomes.",
            "No input is changed and no sequence is submitted to a remote service.",
            "No strong problem detected is not a certificate of MSA correctness.",
        ],
    )


def write_report(report, outdir):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "msa_qc.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    rows = report["reference_comparisons"]
    with (out / "msa_qc.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        for row in rows:
            w.writerow({k: ";".join(v) if isinstance(v, list) else v for k, v in row.items()})
