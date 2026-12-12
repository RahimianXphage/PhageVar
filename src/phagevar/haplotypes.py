"""Reconstruct full sample sequences from original alignment events.

This checks representation consistency, not historical mutations, homology,
physical topology, or coordinate-dependent CDS attribution.
"""

import hashlib
from collections import Counter, defaultdict

DNA = set("ACGT")
FIELDS = [
    "sample",
    "event_count",
    "status",
    "expected_bases",
    "reconstructed_bases",
    "first_differing_query_base_1based",
    "expected_sequence_sha256",
    "reconstructed_sequence_sha256",
    "detail",
]


def sha(sequence):
    return hashlib.sha256(sequence.encode()).hexdigest()


def reconstruct(reference, events):
    reference = str(reference).upper()
    if not reference or set(reference) - DNA:
        raise ValueError("Reconstruction requires a nonempty definite A/C/G/T reference")
    bases = list(reference)
    occupied = set()
    insertions = defaultdict(list)
    deletions = []
    for event in events:
        kind = event["class"]
        p = int(event["reference_position_1based"])
        deleted = event["ref"].upper()
        inserted = event["alt"].upper()
        if set(deleted + inserted) - DNA:
            raise ValueError("Reconstruction events must have definite alleles")
        if kind == "SNV":
            if len(deleted) != 1 or len(inserted) != 1 or deleted == inserted:
                raise ValueError("Invalid SNV event")
        elif kind == "deletion":
            if not deleted or inserted:
                raise ValueError("Invalid pure deletion event")
        elif kind == "insertion":
            if deleted or not inserted:
                raise ValueError("Invalid pure insertion event")
        else:
            raise ValueError("Only original SNV/pure insertion/deletion events are supported")
        start = p if kind == "insertion" else p - 1
        stop = start + len(deleted)
        if start < 0 or stop > len(reference):
            raise ValueError("Event is outside reference coordinates")
        if reference[start:stop] != deleted:
            raise ValueError("Event reference allele mismatch")
        if kind == "insertion":
            insertions[start].append((event.get("alignment_start_1based"), inserted))
        else:
            points = set(range(start, stop))
            if points & occupied:
                raise ValueError("Overlapping reference-changing events")
            occupied.update(points)
            if kind == "deletion":
                deletions.append((start, stop))
                bases[start:stop] = [""] * len(deleted)
            else:
                bases[start] = inserted
    for anchor, values in insertions.items():
        if any(lo < anchor < hi for lo, hi in deletions):
            raise ValueError("Insertion anchor lies inside a deleted reference interval")
        if len(values) > 1:
            if any(k in (None, "") for k, _ in values):
                raise ValueError("Multiple insertions at one anchor require alignment order")
            order = [int(k) for k, _ in values]
            if len(set(order)) != len(order):
                raise ValueError("Duplicate insertion alignment order")
            values.sort(key=lambda value: int(value[0]))
        insertions[anchor] = "".join(value for _, value in values)
    return "".join(insertions.get(i, "") + (bases[i] if i < len(bases) else "") for i in range(len(bases) + 1))


def audit(reference, genomes, reference_id, events):
    reference = str(reference).upper()
    by_sample = defaultdict(list)
    for event in events:
        if event["sample"] not in genomes or event["sample"] == reference_id:
            raise ValueError("Haplotype event sample is not a query")
        by_sample[event["sample"]].append(event)
    rows = []
    for name, genome in genomes.items():
        if name == reference_id:
            continue
        target = str(genome).upper()
        row = {
            "sample": name,
            "event_count": len(by_sample[name]),
            "status": "",
            "expected_bases": len(target),
            "reconstructed_bases": "",
            "first_differing_query_base_1based": "",
            "expected_sequence_sha256": sha(target),
            "reconstructed_sequence_sha256": "",
            "detail": "",
        }
        if set(reference + target) - DNA:
            row.update(
                status="not_evaluated_ambiguous_input",
                detail="Full definite-allele sequence reconstruction is not asserted across unknown bases",
            )
        else:
            try:
                rebuilt = reconstruct(reference, by_sample[name])
                row.update(reconstructed_bases=len(rebuilt), reconstructed_sequence_sha256=sha(rebuilt))
                if rebuilt == target:
                    row.update(
                        status="exact_sequence_match",
                        detail="Original event set reconstructs the supplied ungapped sample; no biological truth inferred",
                    )
                else:
                    first = next(
                        (i + 1 for i, (a, b) in enumerate(zip(rebuilt, target)) if a != b),
                        min(len(rebuilt), len(target)) + 1,
                    )
                    row.update(
                        status="sequence_mismatch",
                        first_differing_query_base_1based=first,
                        detail="Reported original events do not reconstruct supplied sample sequence",
                    )
            except (ValueError, KeyError, TypeError) as exc:
                row.update(status="invalid_event_set", detail=str(exc))
        rows.append(row)
    return rows


def summarize(rows):
    return {
        "scope": "Full linear sequence reconstruction from original alignment events",
        "sample_status_counts": dict(Counter(r["status"] for r in rows)),
        "failed_samples": [r["sample"] for r in rows if r["status"] in {"sequence_mismatch", "invalid_event_set"}],
        "limitations": [
            "Sequence agreement does not establish historical event decomposition, homology, physical topology or CDS attribution.",
            "Ambiguous reference/query bases are not evaluated; definite variant tables cannot represent all uncertainty.",
            "Normalized independent alleles must not be composed as a sample haplotype. Original events are used.",
        ],
    }


def audit_alignment(msa, reference_id, variants, outdir):
    from Bio import AlignIO

    from . import __version__
    from .boundaries import digest, fresh, write_json, write_table
    from .normalization import read_variants

    records = list(AlignIO.read(msa, "fasta"))
    if len(records) < 2 or len({r.id for r in records}) != len(records):
        raise ValueError("Haplotype audit requires at least two unique MSA sequence IDs")
    genomes = {r.id: str(r.seq).upper().replace("-", "") for r in records}
    if reference_id not in genomes:
        raise ValueError("Haplotype reference ID is missing from MSA")
    if any(set(s) - set("ACGTRYSWKMBDHVN") for s in genomes.values()):
        raise ValueError("Only IUPAC DNA and alignment gaps are supported")
    rows = audit(genomes[reference_id], genomes, reference_id, read_variants(variants))
    report = {
        "software": "PhageVar",
        "version": __version__,
        "reference_id": reference_id,
        **summarize(rows),
        "inputs": {"msa_sha256": digest(msa), "variants_sha256": digest(variants)},
    }
    out = fresh(outdir)
    write_table(out / "haplotype_audit.tsv", FIELDS, rows)
    write_json(out / "haplotype_summary.json", report)
    return report
