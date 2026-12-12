"""Optional, literal-IUPAC global affine alignment and sensitivity workflow.

This module never rotates genomes, infers insertion homology between queries,
repairs annotations, or selects an alignment as biological truth.
"""

import csv
import importlib.metadata
import re
import tempfile
import time
from collections import Counter, defaultdict
from contextlib import contextmanager
from pathlib import Path

from Bio import AlignIO, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from . import __version__
from .boundaries import digest, write_json, write_table

PARAMETERS = {
    "A": {"mismatch": 4, "gap_opening": 6, "gap_extension": 2},
    "B": {"mismatch": 4, "gap_opening": 12, "gap_extension": 1},
}
DNA = set("ACGTRYSWKMBDHVN")
LIMITATIONS = [
    "Global reference-anchored alignment; no rotation, reverse-complement or rearrangement correction.",
    "IUPAC symbols compare literally; unknown biological bases remain unresolved.",
    "Inserted strings at the same reference anchor are left-justified, not aligned to one another.",
    "Agreement under two settings is computational consistency, not biological validation or a probability.",
    "Only independent SNVs and pure indels are normalized; complex decompositions can differ.",
    "Consequences use original alignment placements; normalized alleles are not reannotated.",
    "Existing annotation, boundary, ambiguity and MSA review statuses remain in force.",
]


def _aligner_class():
    try:
        from pywfa import WavefrontAligner
    except ImportError as exc:
        raise ValueError(
            "Optional affine alignment dependency is unavailable; install phagevar[alignment]. Existing --msa analysis does not require it."
        ) from exc
    return WavefrontAligner


def _inputs(fasta, genbank, reference_id):
    records = list(SeqIO.parse(fasta, "fasta"))
    if len(records) < 2 or any(not len(r.seq) for r in records):
        raise ValueError("Unaligned FASTA requires a reference and at least one nonempty query")
    if len({r.id for r in records}) != len(records):
        raise ValueError("FASTA identifiers must be unique")
    for record in records:
        if set(str(record.seq).upper()) - DNA:
            raise ValueError(f"Unaligned FASTA requires ungapped IUPAC DNA: {record.id}")
    annotations = list(SeqIO.parse(genbank, "genbank"))
    if len(annotations) != 1:
        raise ValueError("Affine alignment requires a single-record GenBank")
    reference = str(annotations[0].seq).upper()
    candidates = [
        r for r in records if str(r.seq).upper() == reference and (reference_id is None or r.id == reference_id)
    ]
    if len(candidates) != 1:
        raise ValueError(
            "Reference match is missing or ambiguous; supply --reference-id with an exact GenBank sequence match"
        )
    return records, candidates[0].id, reference


@contextmanager
def _output(outdir):
    """Publish a complete directory; failures leave existing inputs untouched."""
    destination = Path(outdir).absolute()
    if destination.is_symlink() or (destination.exists() and (not destination.is_dir() or any(destination.iterdir()))):
        raise ValueError("Choose a fresh output directory; existing results will not be overwritten")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".phagevar-", dir=destination.parent) as temp:
        stage = Path(temp) / "results"
        stage.mkdir()
        yield stage
        if destination.exists():
            if not destination.is_dir() or any(destination.iterdir()):
                raise ValueError("Output directory changed during processing; refusing to overwrite it")
            destination.rmdir()
        stage.rename(destination)


def _project(reference, query, cigar, params):
    """Validate the entire path, literal bases and affine cost before projection."""
    tokens = re.findall(r"(\d+)([MXID=])", cigar)
    if not tokens or "".join(n + op for n, op in tokens) != cigar:
        raise ValueError("Unsupported or malformed alignment CIGAR")
    bases = ["-"] * len(reference)
    insertions = defaultdict(str)
    ri = qi = cost = 0
    previous = None
    for count, op in tokens:
        n = int(count)
        if n < 1:
            raise ValueError("Zero-length alignment CIGAR operation")
        dr, dq = (0 if op == "I" else n), (0 if op == "D" else n)
        if ri + dr > len(reference) or qi + dq > len(query):
            raise ValueError("Alignment CIGAR exceeds input sequence length")
        if op in "MX=":
            a, b = reference[ri : ri + n], query[qi : qi + n]
            if op in "M=" and a != b:
                raise ValueError("Alignment match operation contradicts input bases")
            if op == "X" and any(x == y for x, y in zip(a, b)):
                raise ValueError("Alignment mismatch operation contradicts input bases")
            bases[ri : ri + n] = b
            cost += params["mismatch"] * (n if op == "X" else 0)
        elif op == "I":
            insertions[ri] += query[qi : qi + n]
        if op in "ID":
            cost += params["gap_extension"] * n
            if previous != op:
                cost += params["gap_opening"]
        ri += dr
        qi += dq
        previous = op
    if ri != len(reference) or qi != len(query):
        raise ValueError("Alignment CIGAR does not consume both complete sequences")
    return bases, insertions, cost


def _align(records, reference_id, reference, out, model, aligner_class):
    params = PARAMETERS[model]
    aligner = aligner_class(reference, span="end-to-end", scope="full", heuristic=None, memory_mode="biwfa", **params)
    width = defaultdict(int)
    projected, logs = {}, []
    start = time.monotonic()
    for record in records:
        query = str(record.seq).upper()
        aligner(query, clip_cigar=False)
        if aligner.status != 0:
            raise ValueError(f"Affine alignment failed for {record.id}: status {aligner.status}")
        bases, insertions, cost = _project(reference, query, aligner.cigarstring, params)
        if aligner.score != -cost:
            raise ValueError(f"Affine score/path disagreement for {record.id}")
        projected[record.id] = bases, insertions
        for anchor, text in insertions.items():
            width[anchor] = max(width[anchor], len(text))
        logs.append(
            {"sample": record.id, "score": aligner.score, "status": aligner.status, "cigar": aligner.cigarstring}
        )
    outputs = []
    for record in records:
        bases, insertions = projected[record.id]
        pieces = []
        for i in range(len(reference) + 1):
            if i in width:
                pieces.append(insertions.get(i, "").ljust(width[i], "-"))
            if i < len(reference):
                pieces.append(bases[i])
        text = "".join(pieces)
        if text.replace("-", "") != str(record.seq).upper():
            raise ValueError(f"Alignment failed input-preservation check for {record.id}")
        outputs.append(SeqRecord(Seq(text), id=record.id, description="reference-anchored affine alignment"))
    SeqIO.write(outputs, out / "alignment.fasta", "fasta")
    provenance = {
        "software": "PhageVar",
        "version": __version__,
        "library": "pywfa",
        "library_version": importlib.metadata.version("pywfa"),
        "reference_id": reference_id,
        "model": model,
        "parameters": dict(params),
        "span": "end-to-end",
        "scope": "full",
        "heuristic": None,
        "memory_mode": "biwfa",
        "clip_cigar": False,
        "match_cost": 0,
        "gap_cost": "gap_opening + gap_extension * length",
        "IUPAC_policy": "literal equality, wildcard disabled",
        "input_sequences_preserved": True,
        "elapsed_seconds": time.monotonic() - start,
        "alignments": logs,
        "limitations": LIMITATIONS,
    }
    write_json(out / "alignment_provenance.json", provenance)
    return provenance


def _source_manifest(fasta, genbank):
    return {
        key: {"name": Path(path).name, "sha256": digest(path)} for key, path in [("fasta", fasta), ("genbank", genbank)]
    }


def align(fasta, genbank, outdir, reference_id=None, model="A"):
    if model not in PARAMETERS:
        raise ValueError("Affine model must be A or B")
    records, reference_id, reference = _inputs(fasta, genbank, reference_id)
    aligner_class = _aligner_class()
    with _output(outdir) as out:
        result = _align(records, reference_id, reference, out, model, aligner_class)
        result["inputs"] = _source_manifest(fasta, genbank)
        from .msa_qc import assess, write_report

        qc = assess(list(AlignIO.read(out / "alignment.fasta", "fasta")), reference_id)
        qc["input_sha256"] = digest(out / "alignment.fasta")
        qc["analysis_allowed"] = qc["status"] != "blocked"
        write_report(qc, out)
        result["msa_qc_status"] = qc["status"]
        result["status"] = "blocked" if qc["status"] == "blocked" else "alignment_created"
        write_json(out / "alignment_provenance.json", result)
    return result


def _read(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _sensitivity_tables(comparison):
    """Retain original review fields; agreement never clears review statuses."""
    alleles = _read(comparison / "allele_comparison.tsv")
    for row in alleles:
        row["alignment_sensitivity"] = (
            "agreement_under_tested_settings"
            if row["comparison_status"] == "same_normalized_allele_count"
            else "alignment_sensitive"
        )
    cds = _read(comparison / "CDS_comparison.tsv")
    for row in cds:
        row["alignment_sensitivity"] = (
            "unresolved"
            if row["comparison_status"] == "unresolved_in_one_or_both_runs"
            else "agreement_under_tested_settings"
            if row["comparison_status"] == "same_protein_and_terms"
            else "alignment_sensitive"
        )
    for name, rows, fallback in [
        ("allele_sensitivity.tsv", alleles, ["sample", "comparison_status", "alignment_sensitivity"]),
        ("CDS_sensitivity.tsv", cds, ["sample", "feature_id", "comparison_status", "alignment_sensitivity"]),
    ]:
        write_table(comparison / name, list(rows[0]) if rows else fallback, rows)
    return alleles, cds


def sensitivity(fasta, genbank, outdir, reference_id=None, local_anchors=False, local_flank=500):
    if local_flank < 0:
        raise ValueError("Local flank must be nonnegative")
    records, reference_id, reference = _inputs(fasta, genbank, reference_id)
    aligner_class = _aligner_class()
    from .comparison import compare_runs
    from .core import analyze
    from .msa_qc import assess, write_report

    with _output(outdir) as out:
        qc_statuses = {}
        for model in PARAMETERS:
            folder = out / model
            folder.mkdir()
            provenance = _align(records, reference_id, reference, folder, model, aligner_class)
            provenance["inputs"] = _source_manifest(fasta, genbank)
            write_json(folder / "alignment_provenance.json", provenance)
            qc = assess(list(AlignIO.read(folder / "alignment.fasta", "fasta")), reference_id)
            qc["input_sha256"] = digest(folder / "alignment.fasta")
            qc["analysis_allowed"] = qc["status"] != "blocked"
            write_report(qc, folder / "preflight")
            qc_statuses[model] = qc["status"]
        summary = {
            "software": "PhageVar",
            "version": __version__,
            "schema_version": 1,
            "reference_id": reference_id,
            "inputs": _source_manifest(fasta, genbank),
            "models": PARAMETERS,
            "msa_qc_statuses": qc_statuses,
            "limitations": LIMITATIONS,
            "automatic_alignment_selection": False,
        }
        if "blocked" in qc_statuses.values():
            summary.update(
                status="blocked",
                comparison_performed=False,
                reason="MSA QC blocked one or both alignments; inspect A/preflight and B/preflight. No automatic override.",
            )
        else:
            for model in PARAMETERS:
                analyze(out / model / "alignment.fasta", genbank, out / model / "analysis", reference_id)
            comparison = compare_runs(
                out / "A/analysis",
                out / "B/analysis",
                out / "A/alignment.fasta",
                out / "B/alignment.fasta",
                out / "comparison",
            )
            from .review import write_review

            review_report = write_review(
                out / "A/analysis", out / "B/analysis", genbank, out / "comparison", out / "comparison"
            )
            from .mapping_stability import write_mapping_review

            write_mapping_review(
                out / "A/alignment.fasta",
                out / "B/alignment.fasta",
                genbank,
                out / "comparison",
                out / "comparison",
                review_report,
            )
            if local_anchors:
                from .local_support import from_review

                review_report["local_anchor_audit"] = from_review(
                    out / "A/alignment.fasta",
                    out / "B/alignment.fasta",
                    genbank,
                    reference_id,
                    out / "comparison",
                    out / "comparison/local_anchors",
                    local_flank,
                )
                write_json(out / "comparison/review_summary.json", review_report)
            alleles, cds = _sensitivity_tables(out / "comparison")
            allele_counts = dict(Counter(r["alignment_sensitivity"] for r in alleles))
            cds_counts = dict(Counter(r["alignment_sensitivity"] for r in cds))
            source_reviews = Counter(
                status
                for row in alleles
                for side in ["left_source_review_statuses", "right_source_review_statuses"]
                for status in row[side].split(";")
                if status
            )
            review = (
                any(v != "no_strong_problem_detected" for v in qc_statuses.values())
                or allele_counts.get("alignment_sensitive", 0)
                or cds_counts.get("alignment_sensitive", 0)
                or cds_counts.get("unresolved", 0)
                or any(status != "unchanged_representation" for status in source_reviews)
            )
            summary.update(
                status="review_required" if review else "agreement_under_tested_settings",
                comparison_performed=True,
                CDS_review=review_report,
                allele_status_counts=allele_counts,
                source_review_status_counts=dict(source_reviews),
                CDS_status_counts=cds_counts,
                comparison_summary=comparison,
            )
        write_json(out / "sensitivity_summary.json", summary)
        files = sorted(p for p in out.rglob("*") if p.is_file())
        (out / "SHA256SUMS.txt").write_text(
            "".join(f"{digest(p)}  {p.relative_to(out).as_posix()}\n" for p in files), encoding="utf-8"
        )
    return summary
