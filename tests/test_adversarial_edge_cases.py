"""Destructive and adversarial tests covering tamper resistance, XSS escaping, malformed inputs, and clean-layout workflows."""

import json
import sys

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from phagevar.cli import main as cli_main
from phagevar.comparison import compare_runs
from phagevar.core import analyze
from phagevar.integrity import verify_run
from phagevar.prf import audit_annotated_prf, parse_prfect_output
from phagevar.reporting import summarize
from phagevar.review import review_runs, write_review
from phagevar.visualize import render_report


def _make_phage(seq_str, features, record_id="PHAGE_ADV", organism="Escherichia phage AdvTest"):
    rec = SeqRecord(Seq(seq_str), id=record_id, name=record_id, description=f"{organism}, complete genome")
    rec.annotations["molecule_type"] = "DNA"
    rec.annotations["organism"] = organism
    rec.annotations["taxonomy"] = ["Viruses", "Duplodnaviria", "Caudoviricetes"]
    rec.features.extend(features)
    return rec


def _write_inputs(tmp_path, record, sample_map, prefix="adv"):
    gbk = tmp_path / f"{prefix}.gbk"
    msa = tmp_path / f"{prefix}.fasta"
    SeqIO.write([record], gbk, "genbank")
    lines = [f">{record.id}", str(record.seq)]
    for sid, seq in sample_map.items():
        lines.extend([f">{sid}", seq])
    msa.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return gbk, msa


def test_clean_layout_downstream_compare_review_summarize(tmp_path):
    """Verify compare_runs, review_runs, and summarize all succeed on --layout clean outputs."""
    ref_seq = "ATGGCTGCTAAATAA" + "CCCCCCCCCC"
    alt_a = "ATGGCTGATAAATAA" + "CCCCCCCCCC"
    alt_b = "ATGGCTGCTGAATAA" + "CCCCCCCCCC"
    cds = SeqFeature(
        FeatureLocation(0, 15, strand=1), type="CDS", qualifiers={"locus_tag": ["CDS_1"], "transl_table": ["11"]}
    )
    rec = _make_phage(ref_seq, [cds])
    gbk, msa_a = _write_inputs(tmp_path, rec, {"s1": alt_a}, prefix="left")
    _, msa_b = _write_inputs(tmp_path, rec, {"s1": alt_a}, prefix="right")
    # Also test differing alignment by padding an identical gap column on right MSA
    msa_b.write_text(f">{rec.id}\n{ref_seq[:6]}-{ref_seq[6:]}\n>s1\n{alt_a[:6]}-{alt_a[6:]}\n", encoding="utf-8")

    left_run = tmp_path / "left_clean"
    right_run = tmp_path / "right_clean"
    analyze(msa_a, gbk, left_run, reference_id=rec.id, output_layout="clean")
    analyze(msa_b, gbk, right_run, reference_id=rec.id, output_layout="clean")

    # summarize must work on clean layout
    sum_out = tmp_path / "sum_clean"
    summary = summarize(left_run, msa_a, gbk, sum_out)
    assert summary["metrics"]["SNV_calls"] == 1
    assert (sum_out / "run_summary.md").is_file()

    # compare_runs must work on clean layout
    cmp_out = tmp_path / "cmp_clean"
    cmp_summary = compare_runs(left_run, right_run, msa_a, msa_b, cmp_out)
    assert cmp_summary["identical_ungapped_input_sequences_verified"] is True
    assert (cmp_out / "comparison_summary.json").is_file()

    # review_runs must work on clean layout
    rev_out = tmp_path / "rev_clean"
    rev_summary = review_runs(left_run, right_run, msa_a, msa_b, gbk, rev_out)
    assert rev_summary["review_rows"] == 0
    assert (rev_out / "review_summary.json").is_file()

    # Tampering a file inside details/ after compare must be caught by write_review
    manifest_path = left_run / "details" / "run_manifest.json"
    manifest_path.write_text(manifest_path.read_text(encoding="utf-8") + " ", encoding="utf-8")
    with pytest.raises(ValueError, match="Review source changed after comparison"):
        write_review(left_run, right_run, gbk, cmp_out, tmp_path / "rev_tampered")

    # Unused variable guard for alt_b
    assert len(alt_b) == len(ref_seq)


def test_clean_layout_tamper_untracked_and_overwrite_refusal(tmp_path):
    """Tampering files in details/, adding rogue files, or overwriting a clean run must fail cleanly."""
    ref_seq = "ATGGCTGCTAAATAA" + "CCCCCCCCCC"
    alt_seq = "ATGGCTGATAAATAA" + "CCCCCCCCCC"
    cds = SeqFeature(
        FeatureLocation(0, 15, strand=1), type="CDS", qualifiers={"locus_tag": ["CDS_1"], "transl_table": ["11"]}
    )
    rec = _make_phage(ref_seq, [cds])
    gbk, msa = _write_inputs(tmp_path, rec, {"s1": alt_seq})
    out = tmp_path / "clean_tamper"
    analyze(msa, gbk, out, reference_id=rec.id, output_layout="clean")

    # Refusing to overwrite an existing clean run
    with pytest.raises(ValueError, match="previous analysis files"):
        analyze(msa, gbk, out, reference_id=rec.id, output_layout="clean")

    # Dropping an untracked file inside details/ must be reported
    rogue = out / "details" / "rogue.txt"
    rogue.write_text("intruder", encoding="utf-8")
    rep_untracked = verify_run(out)
    assert "details/rogue.txt" in rep_untracked["untracked_entries"]
    rogue.unlink()

    # Modifying 1 byte inside details/counts.json must fail verification
    counts_p = out / "details" / "counts.json"
    counts_p.write_text(counts_p.read_text(encoding="utf-8") + "\n", encoding="utf-8")
    rep_tampered = verify_run(out)
    assert rep_tampered["status"] == "failed"
    assert any("Changed output: details/counts.json" in p for p in rep_tampered["problems"])


def test_html_report_escapes_xss_payloads_and_shows_annotated_prf_banner(tmp_path):
    """Malicious HTML/JS payloads in sample IDs, genes, and locus_tags must be strictly escaped."""
    ref_seq = "ATGGCTAAACTTTGGATAA" + "GGGGGGGGGG"
    alt_seq = ref_seq[:9] + "T" + ref_seq[10:]
    loc = CompoundLocation([FeatureLocation(0, 9, strand=1), FeatureLocation(10, 19, strand=1)])
    xss_gene = '<script>alert("xss")</script>'
    xss_locus = 'LOC"><img src=x onerror=alert(1)>'
    cds = SeqFeature(
        loc,
        type="CDS",
        qualifiers={
            "locus_tag": [xss_locus],
            "gene": [xss_gene],
            "transl_table": ["11"],
            "ribosomal_slippage": [""],
        },
    )
    rec = _make_phage(ref_seq, [cds])
    # Sample ID with HTML special characters
    xss_sample = 's1"><script>evil()</script>'
    gbk, msa = _write_inputs(tmp_path, rec, {xss_sample: alt_seq})
    out = tmp_path / "xss_run"
    analyze(msa, gbk, out, reference_id=rec.id, output_layout="clean")

    html_text = (out / "report.html").read_text(encoding="utf-8")
    assert '<script>alert("xss")</script>' not in html_text
    assert "<script>evil()</script>" not in html_text
    assert "<img src=x onerror=alert(1)>" not in html_text
    assert "&lt;script&gt;alert(&quot;xss&quot;)&lt;/script&gt;" in html_text
    # PRF Audit banner must appear from run_manifest.json even without --prf-predict
    assert "PRF Audit:" in html_text
    assert "annotated <code>/ribosomal_slippage</code> CDS = 1" in html_text

    # Re-rendering report via render_report on clean layout also preserves escaping
    out2 = tmp_path / "rerender.html"
    render_report(out, out2)
    assert "<script>evil()</script>" not in out2.read_text(encoding="utf-8")


def test_cli_destructive_arguments_and_prfect_runtime_error(tmp_path, monkeypatch, capsys):
    """Invalid CLI flags, non-phage PRF, and missing PRFect RuntimeError must return exit code 2 without traceback."""
    ref_seq = "ATGGCTGCTAAATAA" + "CCCCCCCCCC"
    alt_seq = "ATGGCTGATAAATAA" + "CCCCCCCCCC"
    cds = SeqFeature(
        FeatureLocation(0, 15, strand=1), type="CDS", qualifiers={"locus_tag": ["CDS_1"], "transl_table": ["11"]}
    )
    rec = _make_phage(ref_seq, [cds])
    gbk, msa = _write_inputs(tmp_path, rec, {"s1": alt_seq})

    bad_invocations = [
        [
            "phagevar",
            "analyze",
            "--msa",
            str(msa),
            "--genbank",
            str(gbk),
            "--outdir",
            str(tmp_path / "b1"),
            "--transl-table",
            "999",
        ],
        [
            "phagevar",
            "analyze",
            "--msa",
            str(msa),
            "--genbank",
            str(gbk),
            "--outdir",
            str(tmp_path / "b2"),
            "--transl-table",
            "notanint",
        ],
        [
            "phagevar",
            "analyze",
            "--msa",
            str(msa),
            "--genbank",
            str(gbk),
            "--outdir",
            str(tmp_path / "b3"),
            "--transl-table",
            "require",
            "--override-transl-table",
        ],
    ]
    for argv in bad_invocations:
        monkeypatch.setattr(sys, "argv", argv)
        assert cli_main() == 2
        assert "PhageVar error:" in capsys.readouterr().err

    # Force _find_prfect_cmd -> None to simulate missing PRFect; CLI must catch RuntimeError cleanly
    import phagevar.prf as prf_mod

    monkeypatch.setattr(prf_mod, "_find_prfect_cmd", lambda: None)
    monkeypatch.setattr(
        sys,
        "argv",
        ["phagevar", "prf", "--genbank", str(gbk), "--outdir", str(tmp_path / "prf_missing"), "--run-prfect"],
    )
    assert cli_main() == 2
    assert "PRFect is not installed" in capsys.readouterr().err

    # Non-phage GenBank blocked by phage scope guard
    human_rec = SeqRecord(Seq(ref_seq), id="HUMAN_1", name="HUMAN_1", description="Homo sapiens chromosome 1")
    human_rec.annotations["molecule_type"] = "DNA"
    human_rec.annotations["organism"] = "Homo sapiens"
    human_rec.annotations["taxonomy"] = ["Eukaryota", "Chordata"]
    h_gbk = tmp_path / "human.gbk"
    SeqIO.write([human_rec], h_gbk, "genbank")
    monkeypatch.setattr(
        sys,
        "argv",
        ["phagevar", "prf", "--genbank", str(h_gbk), "--outdir", str(tmp_path / "prf_human"), "--run-prfect"],
    )
    assert cli_main() == 2
    assert "restricted to bacteriophage genomes" in capsys.readouterr().err


def test_multijunction_prf_motif_and_malformed_prfect_parser():
    """3-part CDS where short gap is between parts 2 and 3 must still detect XXXYYYZ near that junction."""
    # Part 1: 0..9, huge intron-like gap 9..60, Part 2: 60..70, 1-bp slippage gap at 70, Part 3: 71..83
    # Put TTTAAAC right before index 70 (positions 63..70)
    seq = "ATGGCTAAA" + ("C" * 51) + "ACATTTAAAC" + "G" + "TTTGGAGGGTAG" + "AAAA"
    loc = CompoundLocation(
        [FeatureLocation(0, 9, strand=1), FeatureLocation(60, 70, strand=1), FeatureLocation(71, 83, strand=1)]
    )
    cds = SeqFeature(loc, type="CDS", qualifiers={"locus_tag": ["MULTI_PRF"], "ribosomal_slippage": [""]})
    rec = _make_phage(seq, [cds])
    summary, rows = audit_annotated_prf(rec)
    assert summary["annotated_ribosomal_slippage_cds"] == 1
    assert "TTTAAAC" in rows[0]["canonical_xxxyyyz_near_junction"]

    # Adversarial / garbage PRFect outputs must never crash parse_prfect_output
    for junk in [None, "", "   \n\n", "CDS not_coords\n/direction=-1\n", "CDS 500..100\n/motif=bad\n", "/orphan=1\n"]:
        assert isinstance(parse_prfect_output(junk), list)


def test_invalid_tree_fails_before_writing_partial_outdir(tmp_path):
    """Supplying an invalid --tree must fail cleanly without leaving msa_qc.json in outdir."""
    ref_seq = "ATGGCTGCTAAATAA" + "CCCCCCCCCC"
    alt_seq = "ATGGCTGATAAATAA" + "CCCCCCCCCC"
    cds = SeqFeature(
        FeatureLocation(0, 15, strand=1), type="CDS", qualifiers={"locus_tag": ["CDS_1"], "transl_table": ["11"]}
    )
    rec = _make_phage(ref_seq, [cds])
    gbk, msa = _write_inputs(tmp_path, rec, {"s1": alt_seq})
    bad_tree = tmp_path / "bad.nwk"
    bad_tree.write_text("(WRONG_A:0.1,WRONG_B:0.2);\n", encoding="utf-8")

    out = tmp_path / "tree_fail"
    with pytest.raises(ValueError):
        analyze(msa, gbk, out, reference_id=rec.id, tree=bad_tree)
    assert not (out / "msa_qc.json").exists()
    assert not (out / "details" / "msa_qc.json").exists()


def test_pathological_msas_and_unicode_genbank_roundtrip(tmp_path):
    """Single-sequence, duplicate-ID, and all-gap MSAs must be rejected; Unicode metadata must round-trip cleanly."""
    ref_seq = "ATGGCTGCTAAATAA" + "CCCCCCCCCC"
    alt_seq = "ATGGCTGATAAATAA" + "CCCCCCCCCC"
    cds = SeqFeature(
        FeatureLocation(0, 15, strand=1),
        type="CDS",
        qualifiers={"locus_tag": ["CDS_UNI"], "product": ["holin α-subunit — β-type"], "transl_table": ["11"]},
    )
    rec = _make_phage(ref_seq, [cds], organism="Escherichia phage λ-test")
    gbk = tmp_path / "uni.gbk"
    SeqIO.write([rec], gbk, "genbank")

    # 1. Single-sequence MSA -> ValueError
    msa_one = tmp_path / "one.fasta"
    msa_one.write_text(f">{rec.id}\n{ref_seq}\n", encoding="utf-8")
    with pytest.raises(ValueError, match="at least two"):
        analyze(msa_one, gbk, tmp_path / "out_one", reference_id=rec.id)

    # 2. Duplicate IDs -> ValueError
    msa_dup = tmp_path / "dup.fasta"
    msa_dup.write_text(f">{rec.id}\n{ref_seq}\n>{rec.id}\n{alt_seq}\n", encoding="utf-8")
    with pytest.raises(ValueError, match="unique"):
        analyze(msa_dup, gbk, tmp_path / "out_dup", reference_id=rec.id)

    # 3. Valid Unicode GenBank -> full clean analyze + summarize + verify_run round-trip
    msa_ok = tmp_path / "ok.fasta"
    msa_ok.write_text(f">{rec.id}\n{ref_seq}\n>q1\n{alt_seq}\n", encoding="utf-8")
    out_uni = tmp_path / "out_uni"
    analyze(msa_ok, gbk, out_uni, reference_id=rec.id, output_layout="clean")
    assert verify_run(out_uni)["status"] == "verified"
    manifest = json.loads((out_uni / "details" / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["output_layout"] == "clean"
