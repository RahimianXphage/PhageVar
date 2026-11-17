import json
from pathlib import Path
import pytest
from phagevar.core import analyze

BASE = Path(__file__).resolve().parents[1] / 'examples'


def test_basic_snv_indel_and_counts(tmp_path):
    report = analyze(BASE / 'MSA.fasta', BASE / 'reference.gbk', tmp_path, 'TEST_PHAGE.1')
    assert report['samples'] == 3
    assert report['alignment_columns'] == 15
    assert report['variable_alignment_columns'] == 2
    assert report['variant_classes'] == {'SNV': 1, 'deletion': 1}
    var = (tmp_path / 'variants.tsv').read_text()
    assert 'sample_snv\tSNV\t5\t5\t5\tA\tG' in var
    assert 'sample_del\tdeletion\t8\t8\t8\tC\t' in var
    consequence = (tmp_path / 'consequences.tsv').read_text()
    assert 'testA' in consequence and 'testB' in consequence
    assert 'frameshift_variant' in consequence
    assert (tmp_path / 'variant_effects.tsv').exists()
    assert json.loads((tmp_path / 'run_manifest.json').read_text())['version'] == __import__('phagevar').__version__


def test_no_matching_reference_is_rejected(tmp_path):
    with pytest.raises(ValueError, match='missing or ambiguous'):
        analyze(BASE / 'MSA.fasta', BASE / 'reference.gbk', tmp_path, 'nonexistent')


def test_duplicate_ids_rejected(tmp_path):
    msa = tmp_path / 'duplicate.fasta'
    msa.write_text('>same\nATGAAACCTGCTTAA\n>same\nATGAGACCTGCTTAA\n')
    with pytest.raises(ValueError, match='identifiers must be unique'):
        analyze(msa, BASE / 'reference.gbk', tmp_path / 'out')
