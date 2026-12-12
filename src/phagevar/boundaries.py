"""Literal sequence provenance and review flags; never infer genome topology."""

import csv
import hashlib
import json
from pathlib import Path

from Bio import AlignIO, SeqIO
from Bio.Seq import Seq

DNA = set("ACGT")
IUPAC = set("ACGTRYSWKMBDHVN")


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def sequence(text):
    value = str(text).upper()
    if not value or set(value) - IUPAC:
        raise ValueError("Expected nonempty ungapped IUPAC DNA")
    return value


def records(path, fmt="auto"):
    if fmt == "auto":
        with Path(path).open(encoding="utf-8") as fh:
            first = next((s.strip() for s in fh if s.strip()), "")
        fmt = "fasta" if first.startswith(">") else "genbank"
    result = list(SeqIO.parse(path, fmt))
    if not result or len({r.id for r in result}) != len(result):
        raise ValueError("Sequence records must be nonempty with unique IDs")
    for r in result:
        sequence(r.seq)
    return result


def terminal_overlap(seq, minimum=20):
    """Longest non-overlapping exact ACGT prefix/suffix, in O(n) time."""
    s = sequence(seq)
    if minimum < 1:
        raise ValueError("Minimum overlap must be positive")
    pi = [0] * len(s)
    for i in range(1, len(s)):
        k = pi[i - 1]
        while k and s[i] != s[k]:
            k = pi[k - 1]
        if s[i] == s[k]:
            k += 1
        pi[i] = k
    valid_prefix = next((i for i, c in enumerate(s) if c not in DNA), len(s))
    k = pi[-1]
    while k and (k > len(s) // 2 or k > valid_prefix):
        k = pi[k - 1]
    k = k if k >= minimum else 0
    return {
        "length_bp": k,
        "minimum_reported_bp": minimum,
        "intervals_1based_inclusive": [[1, k], [len(s) - k + 1, len(s)]] if k else [],
        "status": "terminal_overlap_review" if k else "no_overlap_at_threshold",
        "physical_circularity": "not_established",
    }


def occurrences(s, query):
    start = s.find(query)
    while start >= 0:
        yield start
        start = s.find(query, start + 1)


def audit(genbank, parent=None, parent_id=None, parent_format="auto", minimum=20):
    refs = records(genbank, "genbank")
    if len(refs) != 1:
        raise ValueError("A single-record reference GenBank is required")
    r = refs[0]
    q = sequence(r.seq)
    report = {
        "schema_version": 1,
        "reference_id": r.id,
        "reference_length": len(q),
        "reference_file_sha256": digest(genbank),
        "reference_terminal_overlap": terminal_overlap(q, minimum),
        "reference_changed": False,
        "integration": "not_established",
        "physical_circularity": "not_established",
        "matches": [],
        "coordinate_convention": "1-based inclusive",
        "status": "parent_not_supplied",
    }
    if parent_id and not parent:
        raise ValueError("--parent-id requires --parent")
    if not parent:
        return report
    parents = records(parent, parent_format)
    if parent_id:
        parents = [p for p in parents if p.id == parent_id]
        if not parents:
            raise ValueError("Parent ID does not match a sequence record")
    report["parent_file_sha256"] = digest(parent)
    report["parent_records"] = []
    rc = str(Seq(q).reverse_complement())
    for p in parents:
        s = sequence(p.seq)
        overlap = terminal_overlap(s, minimum)
        report["parent_records"].append({"id": p.id, "length": len(s), "terminal_overlap": overlap})
        for orientation, query in [("+", q), ("-", rc)]:
            for start in occurrences(s, query):
                report["matches"].append(
                    {
                        "parent_id": p.id,
                        "orientation": orientation,
                        "parent_start": start + 1,
                        "parent_end": start + len(q),
                        "left_flank_bp": start,
                        "right_flank_bp": len(s) - start - len(q),
                        "parent_position_formula": f"{start} + reference_position"
                        if orientation == "+"
                        else f"{start + len(q) + 1} - reference_position",
                        "match_basis": "literal_IUPAC_equality" if set(q) - DNA else "exact_ACGT",
                        "ambiguous_reference_bases": sum(c not in DNA for c in q),
                    }
                )
    n = len(report["matches"])
    report["status"] = (
        "unique_exact_match" if n == 1 else "multiple_exact_matches_review" if n else "no_exact_match_review"
    )
    return report


def write_json(path, data):
    Path(path).write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def write_table(path, fields, rows):
    with Path(path).open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def fresh(outdir):
    p = Path(outdir)
    if p.exists() and any(p.iterdir()):
        raise ValueError("Choose a fresh output directory for boundary/junction review")
    p.mkdir(parents=True, exist_ok=True)
    return p


def write_audit(report, outdir):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    write_json(out / "boundary_audit.json", report)
    fields = [
        "parent_id",
        "orientation",
        "parent_start",
        "parent_end",
        "left_flank_bp",
        "right_flank_bp",
        "parent_position_formula",
        "match_basis",
        "ambiguous_reference_bases",
    ]
    write_table(out / "extraction_matches.tsv", fields, report["matches"])


def flag_variants(variants, reference_length, window=100):
    if window < 1:
        raise ValueError("Boundary review window must be positive")
    result = []
    for v in variants:
        start = int(v["reference_position_1based"])
        end = start + max(1, len(v["ref"])) - 1 if v["class"] == "deletion" else start
        near_left = start <= window
        near_right = end > reference_length - window or (
            v["class"] == "insertion" and start >= reference_length - window
        )
        result.append(
            {
                "variant_id": v["variant_id"],
                "sample": v["sample"],
                "reference_position_1based": start,
                "class": v["class"],
                "review_status": "reference_end_review" if near_left or near_right else "outside_reference_end_window",
                "end": "both" if near_left and near_right else "left" if near_left else "right" if near_right else "",
                "window_bp": window,
            }
        )
    return result


def junction_review(msa, reference_id, start, end, original_fasta=None):
    """Summarize a supplied local alignment interval; no automatic joining/alignment."""
    recs = list(AlignIO.read(msa, "fasta"))
    if len(recs) < 2 or len({r.id for r in recs}) != len(recs):
        raise ValueError("Junction alignment needs at least two unique sequence IDs")
    ref = next((r for r in recs if r.id == reference_id), None)
    if ref is None:
        raise ValueError("Junction reference ID not found")
    aligned = {r.id: str(r.seq).upper() for r in recs}
    if any(set(s) - (IUPAC | {"-"}) for s in aligned.values()):
        raise ValueError("Only IUPAC DNA and gaps are accepted")
    cols = [i for i, c in enumerate(aligned[reference_id]) if c != "-"]
    if not 1 <= start <= end <= len(cols):
        raise ValueError("Junction interval must lie within ungapped local reference")
    lo, hi = cols[start - 1], cols[end - 1] + 1
    originals = {r.id: sequence(r.seq) for r in records(original_fasta, "fasta")} if original_fasta else {}
    rows = []
    for r in recs:
        if r.id == reference_id:
            continue
        a, b = aligned[reference_id][lo:hi], aligned[r.id][lo:hi]
        window = aligned[r.id].replace("-", "")
        if not window:
            raise ValueError("Query junction window is entirely gaps")
        continuity = "not_checked"
        if original_fasta:
            raw = originals.get(r.id)
            continuity = (
                "original_id_missing"
                if raw is None
                else "contiguous_forward"
                if window in raw
                else "contiguous_reverse"
                if window in str(Seq(raw).reverse_complement())
                else "not_contiguous_review"
            )
        ambiguous = sum(x not in DNA and x != "-" or y not in DNA and y != "-" for x, y in zip(a, b))
        rows.append(
            {
                "sample": r.id,
                "interval_sequence": b.replace("-", ""),
                "interval_length": len(b.replace("-", "")),
                "definite_substitutions": sum(x in DNA and y in DNA and x != y for x, y in zip(a, b)),
                "inserted_bases": sum(x == "-" and y in DNA for x, y in zip(a, b)),
                "deleted_bases": sum(x in DNA and y == "-" for x, y in zip(a, b)),
                "ambiguous_columns": ambiguous,
                "original_window_continuity": continuity,
                "review_status": "continuity_review"
                if continuity in {"original_id_missing", "not_contiguous_review"}
                else "ambiguity_review"
                if ambiguous
                else "alignment_interval_summary",
            }
        )
    return {
        "schema_version": 1,
        "msa_sha256": digest(msa),
        "original_fasta_sha256": digest(original_fasta) if original_fasta else None,
        "reference_id": reference_id,
        "local_reference_interval": [start, end],
        "interval_edge_insertions": "excluded; only columns between first and last reference interval bases are summarized",
        "physical_circularity": "not_established",
        "variant_calls_changed": False,
        "interpretation": "alignment-specific base counts, not normalized variants or insertion-event counts",
        "samples": rows,
    }
