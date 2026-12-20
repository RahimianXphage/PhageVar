"""Tests for ribosomal slippage, selectable translation tables, PRFect parser, clean layout, and report.html."""

import csv
import json
import sys

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from phagevar.annotation import audit_cds
from phagevar.cli import main as cli_main
from phagevar.comparison import load as load_run
from phagevar.core import analyze
from phagevar.integrity import TOP_LEVEL_CLEAN, verify_run
from phagevar.prf import audit_annotated_prf, is_likely_phage, parse_prfect_output
from phagevar.visualize import render_report


def _make_record(seq_str, features, record_id="PHAGE_TEST", organism="Mycobacterium phage TestPhage"):
    rec = SeqRecord(Seq(seq_str), id=record_id, name=record_id, description=f"{organism}, complete genome")
    rec.annotations["molecule_type"] = "DNA"
    rec.annotations["organism"] = organism
    rec.annotations["taxonomy"] = ["Viruses", "Duplodnaviria", "Caudoviricetes"]
    rec.features.extend(features)
    return rec


def _write_gbk_and_msa(tmp_path, record, sample_seq_map):
    gbk = tmp_path / "ref.gbk"
    SeqIO.write([record], gbk, "genbank")
    msa = tmp_path / "msa.fasta"
    lines = [f">{record.id}", str(record.seq)]
    for name, seq in sample_seq_map.items():
        lines.extend([f">{name}", seq])
    msa.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return gbk, msa


def test_ribosomal_slippage_audit_and_excluded_gap_variant(tmp_path):
    # Two-part joined CDS: 0..9 (ATG GCT AAA) and 10..19 (TTT GGA TAA) -> 18 nt, 1-bp excluded gap at index 9 (pos 10)
    # Put 'C' at index 9 (pos 10), and mutate it to 'T' in sample.
    ref_seq = "ATGGCTAAACTTTGATAA" + "AAAAAAAAAA"
    # Wait: part1 = 0..9 ("ATGGCTAAA"), gap = 9..10 ("C"), part2 = 10..19 ("TTTGATAAA"? let's make exact stop TAA at 16..19)
    # 0..9 = ATGGCTAAA (9 bp), 9 = C, 10..19 = TTTGGATAA (9 bp) -> total 18 bp coding: ATG GCT AAA TTT GGA TAA
    ref_seq = "ATGGCTAAACTTTGGATAA" + "GGGGGGGGGG"
    loc = CompoundLocation([FeatureLocation(0, 9, strand=1), FeatureLocation(10, 19, strand=1)])
    cds = SeqFeature(
        loc,
        type="CDS",
        qualifiers={"locus_tag": ["TAC_PRF"], "gene": ["gp10"], "transl_table": ["11"], "ribosomal_slippage": [""]},
    )
    rec = _make_record(ref_seq, [cds])
    audit = audit_cds(rec, cds)
    assert audit["validation_status"] == "ribosomal_slippage_requires_review"
    assert "ribosomal_slippage" in audit["warning"]

    sample_gap = ref_seq[:9] + "T" + ref_seq[10:]
    gbk, msa = _write_gbk_and_msa(tmp_path, rec, {"gap_snv": sample_gap})
    out = tmp_path / "run_slip"
    analyze(msa, gbk, out, reference_id=rec.id)

    effects = list(csv.DictReader((out / "variant_effects.tsv").open(encoding="utf-8"), delimiter="\t"))
    assert len(effects) == 1
    assert effects[0]["term"] == "ribosomal_slippage_region_variant"
    assert effects[0]["interpretation_status"] == "ribosomal_slippage_requires_review"
    assert effects[0]["feature_id"] == "TAC_PRF"


def test_unannotated_short_gap_join_warns(tmp_path):
    ref_seq = "ATGGCTAAACTTTGGATAA" + "GGGGGGGGGG"
    loc = CompoundLocation([FeatureLocation(0, 9, strand=1), FeatureLocation(10, 19, strand=1)])
    cds = SeqFeature(loc, type="CDS", qualifiers={"locus_tag": ["SHORT_JOIN"], "transl_table": ["11"]})
    rec = _make_record(ref_seq, [cds])
    audit = audit_cds(rec, cds)
    assert "Short-gap joined CDS" in audit["warning"]


def test_genetic_code_11_vs_1_gtg_to_gtt_and_override(tmp_path):
    # Reference starts with GTG GCT TAA (no /transl_table qualifier); sample mutates G->T at pos 3 (GTT GCT TAA)
    ref_seq = "GTGGCTTAA" + "CCCCCCCCCC"
    alt_seq = "GTTGCTTAA" + "CCCCCCCCCC"
    cds = SeqFeature(FeatureLocation(0, 9, strand=1), type="CDS", qualifiers={"locus_tag": ["CDS_GTG"], "transl_table": ["11"]})
    cds_no_qual = SeqFeature(FeatureLocation(0, 9, strand=1), type="CDS", qualifiers={"locus_tag": ["CDS_GTG"]})

    rec_no_qual = _make_record(ref_seq, [cds_no_qual])
    gbk1, msa1 = _write_gbk_and_msa(tmp_path, rec_no_qual, {"mut": alt_seq})

    # Table 11: GTG is start codon -> GTT is start_lost
    out11 = tmp_path / "run_t11"
    analyze(msa1, gbk1, out11, reference_id=rec_no_qual.id, default_table=11)
    eff11 = list(csv.DictReader((out11 / "variant_effects.tsv").open(encoding="utf-8"), delimiter="\t"))
    assert eff11[0]["term"] == "start_lost"

    # Table 1: GTG is Val (not start) -> GTT is Val -> synonymous_variant
    out1 = tmp_path / "run_t1"
    analyze(msa1, gbk1, out1, reference_id=rec_no_qual.id, default_table=1)
    eff1 = list(csv.DictReader((out1 / "variant_effects.tsv").open(encoding="utf-8"), delimiter="\t"))
    assert eff1[0]["term"] == "synonymous_variant"

    # Missing table policy 'unresolved' keeps unannotated CDS unresolved
    out_req = tmp_path / "run_req"
    analyze(msa1, gbk1, out_req, reference_id=rec_no_qual.id, missing_table_policy="unresolved")
    eff_req = list(csv.DictReader((out_req / "variant_effects.tsv").open(encoding="utf-8"), delimiter="\t"))
    assert eff_req[0]["interpretation_status"] == "reference_missing_transl_table_requires_review"

    # Override even when /transl_table=11 is present in GenBank
    rec_with_11 = _make_record(ref_seq, [cds])
    gbk2, msa2 = _write_gbk_and_msa(tmp_path / "sub", rec_with_11, {"mut": alt_seq}) if False else (tmp_path / "r2.gbk", tmp_path / "m2.fasta")
    SeqIO.write([rec_with_11], gbk2, "genbank")
    msa2.write_text(f">{rec_with_11.id}\n{ref_seq}\n>mut\n{alt_seq}\n", encoding="utf-8")
    out_ovr = tmp_path / "run_ovr"
    analyze(msa2, gbk2, out_ovr, reference_id=rec_with_11.id, force_table=1)
    eff_ovr = list(csv.DictReader((out_ovr / "variant_effects.tsv").open(encoding="utf-8"), delimiter="\t"))
    assert eff_ovr[0]["term"] == "synonymous_variant"


def test_genetic_code_15_tag_reassignment(tmp_path):
    # Table 15 reassigns TAG -> Q; mutating TAG -> CAG is synonymous in table 15, stop_lost in table 11
    ref_seq = "ATGTAGTGA" + "AAAAAAAAAA"
    alt_seq = "ATGCAGTGA" + "AAAAAAAAAA"
    cds = SeqFeature(FeatureLocation(0, 9, strand=1), type="CDS", qualifiers={"locus_tag": ["CDS_T15"], "transl_table": ["15"]})
    rec = _make_record(ref_seq, [cds])
    gbk, msa = _write_gbk_and_msa(tmp_path, rec, {"q_mut": alt_seq})
    out = tmp_path / "run_t15"
    analyze(msa, gbk, out, reference_id=rec.id)
    eff = list(csv.DictReader((out / "variant_effects.tsv").open(encoding="utf-8"), delimiter="\t"))
    assert eff[0]["term"] == "synonymous_variant"
    assert eff[0]["amino_acid_ref"] == "Q"
    assert eff[0]["amino_acid_alt"] == "Q"


def test_prf_audit_prfect_parser_and_phage_guard():
    prfect_sample = """
CDS     join(266..13468,13468..21555)
        /ribosomal_slippage
        /direction=-1
        /motif=is_threethree
        /slippery_sequence=tttaaac
        /label=1
        /locus=TEST_PHAGE
        /product="tail assembly chaperone"
"""
    preds = parse_prfect_output(prfect_sample)
    assert len(preds) == 1
    assert preds[0]["start_0based"] == 265
    assert preds[0]["end_0based"] == 21555
    assert preds[0]["direction"] == "-1"
    assert preds[0]["motif"] == "is_threethree"
    assert preds[0]["slippery_sequence"] == "tttaaac"

    phage_rec = _make_record("AAATTTGGGCCC" * 5, [], organism="Escherichia phage T4")
    assert is_likely_phage(phage_rec)[0] is True

    human_rec = SeqRecord(Seq("AAATTTGGGCCC"), id="HUMAN_1", description="Homo sapiens chromosome 1")
    human_rec.annotations["organism"] = "Homo sapiens"
    human_rec.annotations["taxonomy"] = ["Eukaryota", "Metazoa", "Chordata"]
    assert is_likely_phage(human_rec)[0] is False

    # audit_annotated_prf finds canonical XXXYYYZ near junction
    seq = "ATGGCTAAATTTAAACTTTGGATAA"  # TTTAAAC at 9..16 (1-based 10..16), junction at 10
    loc = CompoundLocation([FeatureLocation(0, 10, strand=1), FeatureLocation(11, 25, strand=1)])
    cds = SeqFeature(loc, type="CDS", qualifiers={"locus_tag": ["TAC"], "ribosomal_slippage": [""]})
    rec_prf = _make_record(seq, [cds])
    summary, rows = audit_annotated_prf(rec_prf)
    assert summary["annotated_ribosomal_slippage_cds"] == 1
    assert len(rows) == 1
    assert "TTTAAAC" in rows[0]["canonical_xxxyyyz_near_junction"]


def test_clean_layout_integrity_comparison_and_visualization(tmp_path, monkeypatch):
    ref_seq = "ATGGCTGCTAAATAA" + "CCCCCCCCCC"
    alt_seq = "ATGGCTGATAAATAA" + "CCCCCCCCCC"
    cds = SeqFeature(FeatureLocation(0, 15, strand=1), type="CDS", qualifiers={"locus_tag": ["CDS_1"], "transl_table": ["11"]})
    rec = _make_record(ref_seq, [cds])
    gbk, msa = _write_gbk_and_msa(tmp_path, rec, {"s1": alt_seq})

    out = tmp_path / "clean_run"
    analyze(msa, gbk, out, reference_id=rec.id, output_layout="clean")

    # Root should only contain TOP_LEVEL_CLEAN + result_checksums.json + details/
    root_files = {p.name for p in out.iterdir() if p.is_file()}
    assert root_files == set(TOP_LEVEL_CLEAN) | {"result_checksums.json"}
    assert (out / "details" / "run_manifest.json").is_file()
    assert json.loads((out / "details" / "run_manifest.json").read_text(encoding="utf-8"))["output_layout"] == "clean"

    report = verify_run(out)
    assert report["status"] == "verified"
    assert report["untracked_entries"] == []

    # comparison.load works transparently on clean layout
    manifest, genomes, normalized, cds_rows, ann_rows, raw = load_run(out, msa)
    assert manifest["output_layout"] == "clean"
    assert len(raw) == 1

    html_text = (out / "report.html").read_text(encoding="utf-8")
    assert "PhageVar Visual Report" in html_text
    assert "Variant Effects Explorer" in html_text

    # CLI visualize & tables subcommands
    custom_html = tmp_path / "custom.html"
    monkeypatch.setattr(sys, "argv", ["phagevar", "visualize", "--run", str(out), "--out", str(custom_html)])
    assert cli_main() == 0
    assert custom_html.is_file()

    monkeypatch.setattr(sys, "argv", ["phagevar", "tables"])
    assert cli_main() == 0
