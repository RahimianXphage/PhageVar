"""Phage-scoped programmed ribosomal frameshift (PRF) audit and optional PRFect runner."""

import re
import shutil
import subprocess
import sys
from pathlib import Path

from Bio import SeqIO

from .annotation import short_join_gap_bp, slippage_gap_positions
from .boundaries import fresh, write_json, write_table

PHAGE_KEYWORDS = (
    "phage",
    "bacteriophage",
    "caudoviricetes",
    "caudovirales",
    "myoviridae",
    "siphoviridae",
    "podoviridae",
    "microviridae",
    "inovirus",
    "levivir",
    "tectivir",
    "corticovir",
    "autographivir",
    "strabovir",
    "drexlervir",
    "demerecvir",
    "schitovir",
    "herellevir",
    "ackermannvir",
    "chasevir",
    "prophage",
)

# Canonical XXXYYYZ heptamer slippery motif (overlapping lookahead so adjacent repeats are all found)
_XXXYYYZ_RE = re.compile(r"(?=(([ACGT])\2\2([ACGT])\3\3[ACGT]))")
_JOIN_COORDS_RE = re.compile(r"join\(([^)]+)\)")
_PAIR_RE = re.compile(r"(\d+)\.\.(\d+)")


def is_likely_phage(record):
    """Return (bool, reason) indicating whether a GenBank record is bacteriophage scope."""
    parts = [
        record.description or "",
        str(record.annotations.get("organism", "")),
        str(record.annotations.get("source", "")),
        " ".join(str(t) for t in record.annotations.get("taxonomy", [])),
    ]
    haystack = " ".join(parts).lower()
    for kw in PHAGE_KEYWORDS:
        if kw in haystack:
            return True, f"Matched phage keyword '{kw}'"
    return False, "No bacteriophage keyword found in organism, taxonomy, or description"


def _scan_slippery_motifs(seq, window_start_0, window_end_0):
    """Find canonical XXXYYYZ slippery heptamers inside [window_start_0, window_end_0)."""
    s = max(0, int(window_start_0))
    e = min(len(seq), int(window_end_0))
    sub = seq[s:e].upper()
    hits = []
    for m in _XXXYYYZ_RE.finditer(sub):
        hits.append({"position_1based": s + m.start() + 1, "motif": m.group(1)})
    return hits


def audit_annotated_prf(record):
    """Audit a GenBank record for /ribosomal_slippage and short-gap joined phage CDSs."""
    seq = str(record.seq).upper()
    phage_ok, phage_reason = is_likely_phage(record)
    rows = []
    slippage_cds_count = 0
    short_gap_unannotated_count = 0
    for idx, feat in enumerate(f for f in record.features if f.type == "CDS"):
        q = feat.qualifiers
        fid = q.get("locus_tag", [f"CDS_{idx + 1}"])[0]
        has_slip = "ribosomal_slippage" in q
        gap_bp = short_join_gap_bp(feat)
        if not has_slip and gap_bp is None:
            continue
        if has_slip:
            slippage_cds_count += 1
        elif gap_bp is not None:
            short_gap_unannotated_count += 1
        gaps = slippage_gap_positions(feat)
        parts = sorted(feat.location.parts, key=lambda p: int(p.start))
        junctions = [
            int(left.end) for left, right in zip(parts, parts[1:]) if 0 <= int(right.start) - int(left.end) <= 10
        ]
        if not junctions:
            junctions = [int(parts[0].end) if len(parts) >= 2 else int(feat.location.start)]
        motifs = []
        seen_motifs = set()
        for j0 in junctions:
            for m in _scan_slippery_motifs(seq, j0 - 15, j0 + 15):
                key = (m["position_1based"], m["motif"])
                if key not in seen_motifs:
                    seen_motifs.add(key)
                    motifs.append(m)
        rows.append(
            {
                "feature_id": fid,
                "gene": q.get("gene", [fid])[0],
                "product": q.get("product", [""])[0],
                "strand": feat.location.strand,
                "has_ribosomal_slippage": has_slip,
                "join_parts": len(parts),
                "min_join_gap_bp": gap_bp if gap_bp is not None else "",
                "excluded_gap_positions_1based": ",".join(str(p + 1) for p in gaps),
                "canonical_xxxyyyz_near_junction": ";".join(f"{m['motif']}@{m['position_1based']}" for m in motifs),
                "status": "annotated_ribosomal_slippage" if has_slip else "short_gap_join_review",
            }
        )
    summary = {
        "record_id": record.id,
        "likely_phage": phage_ok,
        "phage_scope_reason": phage_reason,
        "annotated_ribosomal_slippage_cds": slippage_cds_count,
        "short_gap_unannotated_join_cds": short_gap_unannotated_count,
        "total_flagged_cds": len(rows),
    }
    return summary, rows


def parse_prfect_output(text):
    """Parse PRFect GenBank-like output into structured prediction dicts."""
    predictions = []
    current = None

    def _flush():
        if current and current.get("end_0based", 0) > current.get("start_0based", 0):
            predictions.append(current)

    for raw_line in (text or "").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("CDS "):
            _flush()
            m_join = _JOIN_COORDS_RE.search(line)
            pairs = _PAIR_RE.findall(m_join.group(1) if m_join else line)
            if pairs:
                starts = [int(a) - 1 for a, _ in pairs]
                ends = [int(b) for _, b in pairs]
                current = {
                    "location": line[4:].strip(),
                    "start_0based": min(starts),
                    "end_0based": max(ends),
                    "ribosomal_slippage": False,
                    "direction": "",
                    "motif": "",
                    "slippery_sequence": "",
                    "label": "",
                    "locus": "",
                    "product": "",
                }
            else:
                current = None
            continue
        if current is not None and line.startswith("/"):
            body = line[1:]
            if "=" in body:
                key, val = body.split("=", 1)
                val = val.strip().strip('"')
                if key in current:
                    current[key] = val
            elif body == "ribosomal_slippage":
                current["ribosomal_slippage"] = True
    _flush()
    return predictions


def _find_prfect_cmd():
    for name in ("prfect", "prfect.py"):
        found = shutil.which(name)
        if found:
            return [found]
    prfect_in_env = Path(sys.executable).parent / "prfect.py"
    if prfect_in_env.exists():
        return [sys.executable, str(prfect_in_env)]
    prfect_exe = Path(sys.executable).parent / ("prfect.exe" if sys.platform == "win32" else "prfect")
    if prfect_exe.exists():
        return [str(prfect_exe)]
    return None


def run_prfect(genbank_path, allow_non_phage=False):
    """Run PRFect on a single-record phage GenBank file and return parsed predictions."""
    gb_path = Path(genbank_path)
    records = list(SeqIO.parse(str(gb_path), "genbank"))
    if len(records) != 1:
        raise ValueError("PhageVar PRFect integration requires a single-record GenBank file")
    record = records[0]
    phage_ok, reason = is_likely_phage(record)
    if not phage_ok and not allow_non_phage:
        raise ValueError(
            f"PRFect is restricted to bacteriophage genomes in PhageVar ({reason}). "
            "Pass --allow-non-phage-prf to override."
        )
    cmd = _find_prfect_cmd()
    if cmd is None:
        raise RuntimeError("PRFect is not installed in the active environment. Install it with: pip install prfect")
    proc = subprocess.run([*cmd, str(gb_path)], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        err = (proc.stderr or proc.stdout or "").strip()
        raise RuntimeError(f"PRFect exited with code {proc.returncode}: {err}")
    preds = parse_prfect_output(proc.stdout)
    return {
        "tool": "PRFect",
        "record_id": record.id,
        "likely_phage": phage_ok,
        "phage_scope_reason": reason,
        "prediction_count": len(preds),
        "predictions": preds,
    }


def write_prf_audit(audit_summary, audit_rows, outdir, prfect_result=None, create_dir=True):
    """Write prf_audit.json and prf_sites.tsv."""
    out = fresh(outdir) if create_dir else Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    payload = {"annotation_prf_audit": audit_summary}
    if prfect_result is not None:
        payload["prfect"] = prfect_result
    write_json(out / "prf_audit.json", payload)
    fields = [
        "feature_id",
        "gene",
        "product",
        "strand",
        "has_ribosomal_slippage",
        "join_parts",
        "min_join_gap_bp",
        "excluded_gap_positions_1based",
        "canonical_xxxyyyz_near_junction",
        "status",
    ]
    write_table(out / "prf_sites.tsv", fields, audit_rows)
    return payload
