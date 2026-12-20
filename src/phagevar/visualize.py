"""Self-contained interactive HTML report generator for PhageVar runs."""

import csv
import html
import json
from collections import Counter
from pathlib import Path

from . import __version__


def find_output(run_dir, filename):
    """Resolve an output file in either flat (run_dir/name) or clean (run_dir/details/name) layout."""
    run = Path(run_dir)
    direct = run / filename
    if direct.exists():
        return direct
    nested = run / "details" / filename
    if nested.exists():
        return nested
    return None


def _read_tsv(path):
    if path is None or not Path(path).exists():
        return []
    with Path(path).open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _read_json(path):
    if path is None or not Path(path).exists():
        return {}
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _esc(val):
    return html.escape("" if val is None else str(val), quote=True)


def _svg_bar_chart(title, items, color="#2563eb"):
    if not items:
        return f'<div class="chart-card"><h3>{_esc(title)}</h3><p class="muted">No records.</p></div>'
    top = items[:10]
    max_val = max(v for _, v in top) or 1
    row_h = 26
    pad_top = 8
    label_w = 210
    bar_max_w = 220
    height = pad_top + len(top) * row_h + 10
    width = label_w + bar_max_w + 65
    bars = []
    for idx, (label, val) in enumerate(top):
        y = pad_top + idx * row_h
        w = max(2, int(round((val / max_val) * bar_max_w)))
        short_label = label if len(label) <= 28 else label[:25] + "..."
        bars.append(
            f'<text x="{label_w - 8}" y="{y + 16}" text-anchor="end" font-size="11" fill="#334155">{_esc(short_label)}</text>'
            f'<rect x="{label_w}" y="{y + 4}" width="{w}" height="16" rx="4" fill="{color}" opacity="0.88" />'
            f'<text x="{label_w + w + 6}" y="{y + 16}" font-size="11" font-weight="600" fill="#0f172a">{val}</text>'
        )
    return (
        f'<div class="chart-card"><h3>{_esc(title)}</h3>'
        f'<svg viewBox="0 0 {width} {height}" width="100%" role="img" aria-label="{_esc(title)}">'
        + "".join(bars)
        + "</svg></div>"
    )


def _svg_genome_map(genome_len, annotations, variants):
    if genome_len <= 0:
        return ""
    width = 860
    height = 150
    left = 30
    right = 830
    span = right - left
    scale = span / max(1, genome_len)

    # Estimate CDS positions from variants/annotations if exact coords aren't in annotation_checks.tsv
    # Use variant reference positions as markers along genome axis
    var_marks = []
    color_map = {"SNV": "#2563eb", "insertion": "#16a34a", "deletion": "#dc2626"}
    for v in variants[:400]:
        pos = v.get("reference_position_1based")
        if not pos:
            continue
        try:
            x = left + int(pos) * scale
        except ValueError:
            continue
        c = color_map.get(v.get("class", ""), "#64748b")
        var_marks.append(
            f'<line x1="{x:.1f}" y1="44" x2="{x:.1f}" y2="74" stroke="{c}" stroke-width="1.5" opacity="0.8">'
            f"<title>{_esc(v.get('sample'))}: {_esc(v.get('class'))} @ {pos}</title></line>"
        )

    # CDS summary strip showing total CDS count and flagged status
    cds_n = len(annotations)
    step = span / max(1, cds_n)
    cds_rects = []
    for idx, ann in enumerate(annotations[:120]):
        x = left + idx * step
        w = max(2.0, step - 1.5)
        y = 88 if str(ann.get("strand")) != "-1" else 108
        st = ann.get("validation_status", "")
        fill = "#f59e0b" if "review" in st or ann.get("warning") else "#0ea5e9"
        cds_rects.append(
            f'<rect x="{x:.1f}" y="{y}" width="{w:.1f}" height="14" rx="2" fill="{fill}" opacity="0.85">'
            f"<title>{_esc(ann.get('feature_id'))} (strand {ann.get('strand')}, {st})</title></rect>"
        )

    return (
        '<div class="chart-card full-width"><h3>Genome Variant &amp; CDS Overview</h3>'
        f'<svg viewBox="0 0 {width} {height}" width="100%" role="img" aria-label="Genome Variant Map">'
        f'<line x1="{left}" y1="60" x2="{right}" y2="60" stroke="#94a3b8" stroke-width="2" />'
        f'<text x="{left}" y="22" font-size="11" fill="#475569">1 bp</text>'
        f'<text x="{right}" y="22" text-anchor="end" font-size="11" fill="#475569">{genome_len:,} bp</text>'
        f'<text x="{left}" y="38" font-size="10" fill="#64748b">Variants (blue=SNV, green=insertion, red=deletion)</text>'
        + "".join(var_marks)
        + f'<text x="{left}" y="84" font-size="10" fill="#64748b">CDS track ({cds_n} features in order; amber=review/warning)</text>'
        + "".join(cds_rects)
        + "</svg></div>"
    )


def render_report(run_dir, out_html=None):
    """Generate a self-contained interactive HTML report for a PhageVar analysis run."""
    run = Path(run_dir)
    dest = Path(out_html) if out_html else run / "report.html"

    summary = _read_json(find_output(run, "run_summary.json"))
    counts = _read_json(find_output(run, "counts.json"))
    manifest = _read_json(find_output(run, "run_manifest.json"))
    prf_audit = _read_json(find_output(run, "prf_audit.json"))

    samples = _read_tsv(find_output(run, "sample_summary.tsv"))
    variants = _read_tsv(find_output(run, "variants.tsv"))
    effects = _read_tsv(find_output(run, "variant_effects.tsv"))
    annotations = _read_tsv(find_output(run, "annotation_checks.tsv"))

    metrics = summary.get("metrics", {})
    ref_id = summary.get("reference_id") or counts.get("reference_id") or "Unknown"
    ref_bases = counts.get("reference_bases", 0)
    query_count = metrics.get("query_records", max(0, counts.get("samples", 1) - 1))
    var_calls = metrics.get("sample_event_records", len(variants))
    cds_count = len(annotations)
    unresolved_cds = metrics.get("unresolved_combined_CDS_rows", 0)
    table_cfg = manifest.get("translation_table_config", {})
    table_label = (
        f"table={table_cfg.get('default_table', 11)} ({table_cfg.get('missing_table_policy', 'default')})"
        if table_cfg
        else "default (11)"
    )

    class_counts = sorted(Counter(v.get("class", "unknown") for v in variants).items(), key=lambda x: -x[1])
    term_counts = sorted(Counter(e.get("term", "unknown") for e in effects).items(), key=lambda x: -x[1])

    sample_rows_html = "".join(
        "<tr>"
        f"<td><code>{_esc(s.get('sample'))}</code></td>"
        f"<td>{_esc(s.get('SNV_calls'))}</td>"
        f"<td>{_esc(s.get('insertion_events'))}</td>"
        f"<td>{_esc(s.get('deletion_events'))}</td>"
        f"<td>{_esc(s.get('total_events'))}</td>"
        f"<td>{_esc(s.get('unresolved_combined_CDS_rows'))}</td>"
        f"<td>{_esc(s.get('msa_qc_flags') or '-')}</td>"
        f"<td>{_esc(s.get('haplotype_audit_status'))}</td>"
        "</tr>"
        for s in samples
    )

    # Cap interactive DOM rows at 1500 to keep browser responsive on huge MSAs
    shown_effects = effects[:1500]
    unique_samples = sorted({e.get("sample", "") for e in shown_effects if e.get("sample")})
    unique_terms = sorted({e.get("term", "") for e in shown_effects if e.get("term")})
    unique_statuses = sorted(
        {e.get("interpretation_status", "") for e in shown_effects if e.get("interpretation_status")}
    )

    effects_rows_html = "".join(
        "<tr "
        f'data-sample="{_esc(e.get("sample"))}" '
        f'data-term="{_esc(e.get("term"))}" '
        f'data-status="{_esc(e.get("interpretation_status"))}">'
        f"<td><code>{_esc(e.get('sample'))}</code></td>"
        f"<td><code>{_esc(e.get('variant_id'))}</code></td>"
        f"<td><code>{_esc(e.get('feature_id') or '-')}</code></td>"
        f"<td>{_esc(e.get('gene') or '-')}</td>"
        f"<td><code>{_esc(e.get('term'))}</code></td>"
        f'<td><span class="pill {"pill-ok" if e.get("interpretation_status") == "evaluated" else "pill-warn"}">{_esc(e.get("interpretation_status"))}</span></td>'
        f"<td><code>{_esc(e.get('codon_ref'))}->{_esc(e.get('codon_alt'))}</code></td>"
        f"<td><code>{_esc(e.get('amino_acid_ref'))}->{_esc(e.get('amino_acid_alt'))}</code></td>"
        f'<td class="warn-cell">{_esc(e.get("warning"))}</td>'
        "</tr>"
        for e in shown_effects
    )

    prf_banner = ""
    ann_prf = prf_audit.get("annotation_prf_audit") or manifest.get("prf_audit") or {}
    prfect_info = prf_audit.get("prfect", {})
    if prf_audit or ann_prf.get("total_flagged_cds", 0) > 0:
        prf_banner = (
            '<div class="card notice">'
            f"<strong>PRF Audit:</strong> annotated <code>/ribosomal_slippage</code> CDS = {ann_prf.get('annotated_ribosomal_slippage_cds', 0)}, "
            f"short-gap unannotated joins = {ann_prf.get('short_gap_unannotated_join_cds', 0)}"
            + (f", PRFect predictions = {prfect_info.get('prediction_count', 0)}" if prfect_info else "")
            + "</div>"
        )

    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>PhageVar Visual Report — {_esc(ref_id)}</title>
  <style>
    :root {{
      --bg: #f8fafc; --card: #ffffff; --text: #0f172a; --muted: #475569;
      --border: #e2e8f0; --accent: #2563eb;
    }}
    * {{ box-sizing: border-box; }}
    body {{ margin: 0; padding: 24px; background: var(--bg); color: var(--text); font-family: system-ui, -apple-system, Segoe UI, Roboto, sans-serif; line-height: 1.5; }}
    .wrap {{ max-width: 1180px; margin: 0 auto; }}
    header {{ display: flex; flex-wrap: wrap; justify-content: space-between; align-items: baseline; margin-bottom: 18px; }}
    h1 {{ margin: 0; font-size: 1.6rem; }}
    .meta {{ color: var(--muted); font-size: 0.9rem; }}
    .kpis {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); gap: 12px; margin-bottom: 18px; }}
    .kpi, .card, .chart-card {{ background: var(--card); border: 1px solid var(--border); border-radius: 10px; padding: 14px 16px; }}
    .kpi .label {{ font-size: 0.8rem; color: var(--muted); text-transform: uppercase; letter-spacing: 0.03em; }}
    .kpi .val {{ font-size: 1.35rem; font-weight: 700; margin-top: 4px; }}
    .charts {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(360px, 1fr)); gap: 14px; margin-bottom: 18px; }}
    .full-width {{ grid-column: 1 / -1; }}
    h2, h3 {{ margin: 0 0 10px; font-size: 1.05rem; }}
    .notice {{ margin-bottom: 16px; background: #eff6ff; border-color: #bfdbfe; color: #1e3a8a; }}
    .controls {{ display: flex; flex-wrap: wrap; gap: 10px; margin-bottom: 12px; }}
    input, select {{ padding: 7px 10px; border: 1px solid var(--border); border-radius: 7px; font-size: 0.9rem; background: #fff; }}
    .table-wrap {{ overflow-x: auto; max-height: 480px; border: 1px solid var(--border); border-radius: 8px; }}
    table {{ width: 100%; border-collapse: collapse; font-size: 0.86rem; }}
    th, td {{ padding: 8px 10px; border-bottom: 1px solid var(--border); text-align: left; vertical-align: top; }}
    th {{ background: #f1f5f9; position: sticky; top: 0; z-index: 1; }}
    code {{ background: #f1f5f9; padding: 1px 5px; border-radius: 4px; font-size: 0.84em; }}
    .pill {{ display: inline-block; padding: 2px 7px; border-radius: 999px; font-size: 0.78rem; font-weight: 600; }}
    .pill-ok {{ background: #dcfce7; color: #166534; }}
    .pill-warn {{ background: #fef3c7; color: #92400e; }}
    .warn-cell {{ max-width: 280px; color: var(--muted); font-size: 0.82rem; }}
    .muted {{ color: var(--muted); font-size: 0.88rem; }}
  </style>
</head>
<body>
  <div class="wrap">
    <header>
      <h1>PhageVar Visual Report</h1>
      <div class="meta">Version {_esc(__version__)} &nbsp;|&nbsp; Reference: <code>{_esc(ref_id)}</code> &nbsp;|&nbsp; Genetic code: <code>{_esc(table_label)}</code></div>
    </header>

    <div class="kpis">
      <div class="kpi"><div class="label">Reference Length</div><div class="val">{ref_bases:,} bp</div></div>
      <div class="kpi"><div class="label">Query Samples</div><div class="val">{query_count}</div></div>
      <div class="kpi"><div class="label">Variant Calls</div><div class="val">{var_calls}</div></div>
      <div class="kpi"><div class="label">CDS Features</div><div class="val">{cds_count}</div></div>
      <div class="kpi"><div class="label">Unresolved CDS</div><div class="val">{unresolved_cds}</div></div>
      <div class="kpi"><div class="label">MSA QC</div><div class="val">{_esc(summary.get("msa_qc_status", "n/a"))}</div></div>
    </div>

    {prf_banner}

    <div class="charts">
      {_svg_genome_map(ref_bases, annotations, variants)}
      {_svg_bar_chart("Variant Classes", class_counts, "#2563eb")}
      {_svg_bar_chart("Top Independent Effect Terms", term_counts, "#0d9488")}
    </div>

    <div class="card" style="margin-bottom: 18px;">
      <h2>Per-Sample Summary</h2>
      <div class="table-wrap">
        <table>
          <thead><tr><th>Sample</th><th>SNVs</th><th>Insertions</th><th>Deletions</th><th>Total</th><th>Unresolved CDS</th><th>MSA QC Flags</th><th>Haplotype</th></tr></thead>
          <tbody>{sample_rows_html}</tbody>
        </table>
      </div>
    </div>

    <div class="card">
      <h2>Variant Effects Explorer <span class="muted">(showing {len(shown_effects)} of {len(effects)} rows)</span></h2>
      <div class="controls">
        <input id="q" type="search" placeholder="Filter by feature, gene, warning..." oninput="filterRows()" />
        <select id="fSample" onchange="filterRows()"><option value="">All samples</option>{"".join(f'<option value="{_esc(x)}">{_esc(x)}</option>' for x in unique_samples)}</select>
        <select id="fTerm" onchange="filterRows()"><option value="">All terms</option>{"".join(f'<option value="{_esc(x)}">{_esc(x)}</option>' for x in unique_terms)}</select>
        <select id="fStatus" onchange="filterRows()"><option value="">All statuses</option>{"".join(f'<option value="{_esc(x)}">{_esc(x)}</option>' for x in unique_statuses)}</select>
      </div>
      <div class="table-wrap">
        <table id="effectsTable">
          <thead><tr><th>Sample</th><th>ID</th><th>Feature</th><th>Gene</th><th>Term</th><th>Status</th><th>Codon</th><th>AA</th><th>Notes / Warnings</th></tr></thead>
          <tbody>{effects_rows_html}</tbody>
        </table>
      </div>
    </div>
  </div>
  <script>
    function filterRows() {{
      const q = document.getElementById('q').value.toLowerCase();
      const s = document.getElementById('fSample').value;
      const t = document.getElementById('fTerm').value;
      const st = document.getElementById('fStatus').value;
      const rows = document.querySelectorAll('#effectsTable tbody tr');
      for (const r of rows) {{
        const okSample = !s || r.dataset.sample === s;
        const okTerm = !t || r.dataset.term === t;
        const okStatus = !st || r.dataset.status === st;
        const okText = !q || r.textContent.toLowerCase().includes(q);
        r.style.display = (okSample && okTerm && okStatus && okText) ? '' : 'none';
      }}
    }}
  </script>
</body>
</html>
"""
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(doc, encoding="utf-8")
    return str(dest)
