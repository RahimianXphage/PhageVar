import csv
import json
from pathlib import Path

import pytest
from Bio.SeqFeature import SeqFeature, SimpleLocation, CompoundLocation, BeforePosition
from phagevar.mapping_stability import trace, feature_metrics, write_mapping_review


def test_neutral_gap_columns():
    assert trace('A--C-G', 'AT-C-G') == trace('A-CG', 'ATCG') == ([1, 3, 4], {1: [2]})


def test_leading_trailing_insertions_and_gap():
    assert trace('-ACG-', 'T-CGT') == ([None, 2, 3], {0: [1], 3: [4]})


def test_same_letters_different_coordinates():
    feature = SeqFeature(SimpleLocation(0, 3))
    metrics = feature_metrics(feature, trace('AAA-', '-AAA'), trace('-AAA', 'AAA-'))
    assert metrics['same_query_coordinate'] == 0
    assert metrics['different_query_coordinates'] == 1
    assert metrics['gap_in_one'] == 2
    assert metrics['mapping_status'] == 'mapping_disagreement_detected'


def test_insertion_only_difference_is_not_missed():
    a, b = trace('A-AA', 'AC--'), trace('AA-A', 'A-C-')
    assert a[0] == b[0]
    metrics = feature_metrics(SeqFeature(SimpleLocation(0, 3)), a, b)
    assert metrics['first_changed_reference_position_1based'] == ''
    assert metrics['gap_in_one'] == metrics['different_query_coordinates'] == 0
    assert metrics['changed_internal_insertion_anchors'] == 2
    assert json.loads(metrics['changed_insertion_anchors_0_to_L_json']) == [1, 2]
    assert metrics['mapping_status'] == 'mapping_disagreement_detected'


def test_reverse_joined_reused_positions_are_deduplicated():
    f = SeqFeature(CompoundLocation([SimpleLocation(4, 7, strand=-1), SimpleLocation(2, 5, strand=-1)]))
    metrics = feature_metrics(f, (list(range(1, 9)), {}), (list(range(1, 9)), {}))
    assert metrics['reference_bases_unique'] == 5
    assert metrics['reused_coordinate_occurrences'] == 1
    assert metrics['same_query_coordinate'] == 5


def test_join_excluded_bases_do_not_enter_counts():
    f = SeqFeature(CompoundLocation([SimpleLocation(0, 2), SimpleLocation(4, 6)]))
    metrics = feature_metrics(f, ([1, 2, 3, 4, 5, 6], {}), ([1, 2, None, None, 5, 6], {3: [3]}))
    assert metrics['same_query_coordinate'] == 4
    assert metrics['gap_in_one'] == 0
    assert metrics['mapping_status'] == 'no_mapping_disagreement_under_tested_alignments'


def test_shared_deletions_are_separate_from_shared_mapping():
    metrics = feature_metrics(SeqFeature(SimpleLocation(0, 3)), ([None, 1, None], {}), ([None, 1, None], {}))
    assert metrics['gap_in_both'] == 2 and metrics['same_query_coordinate'] == 1


def test_boundary_precedence_and_anchor_zero():
    f = SeqFeature(CompoundLocation([SimpleLocation(0, 3), SimpleLocation(2, 5)]))
    metrics = feature_metrics(f, ([1, 2, 3, 4, 5], {0: [9], 2: [10]}), ([1, 2, 3, 4, 5], {}))
    assert metrics['changed_boundary_insertion_anchors'] == 2
    assert metrics['changed_internal_insertion_anchors'] == 0
    assert json.loads(metrics['changed_insertion_anchors_0_to_L_json']) == [0, 2]


@pytest.mark.parametrize('feature,expected', [
    (SeqFeature(), 'not_evaluated_missing_location'),
    (SeqFeature(SimpleLocation(BeforePosition(0), 3)), 'not_evaluated_fuzzy_location'),
])
def test_unavailable_locations_have_no_metrics(feature, expected):
    assert feature_metrics(feature, ([], {}), ([], {})) == {'mapping_status': expected}


@pytest.mark.parametrize('feature,left,right', [
    (SeqFeature(SimpleLocation(0, 4)), ([1, 2], {}), ([1, 2], {})),
    (SeqFeature(SimpleLocation(0, 2)), ([1, 2], {}), ([1], {})),
    (SeqFeature(SimpleLocation(0, 0)), ([1, 2], {}), ([1, 2], {})),
])
def test_invalid_bounds_rejected(feature, left, right):
    with pytest.raises(ValueError, match='bounds'):
        feature_metrics(feature, left, right)


def test_trace_length_mismatch():
    with pytest.raises(ValueError, match='lengths'):
        trace('AC', 'A')


def test_review_integration_retains_existing_rows(tmp_path):
    from test_review import fixture
    from phagevar.review import review_runs
    gb, left, right, ma, mb = fixture(tmp_path)
    report = review_runs(left, right, ma, mb, gb, tmp_path / 'review')
    output = tmp_path / 'review'
    rows = list(csv.DictReader((output / 'CDS_mapping_stability.tsv').open(), delimiter='\t'))
    assert len(rows) == report['review_rows'] == report['mapping_stability']['rows'] == 1
    assert rows[0]['comparison_status'] == 'CDS_summary_presence_disagreement'
    assert rows[0]['mapping_status'] == 'mapping_disagreement_detected'
    original = next(csv.DictReader((output / 'CDS_review.tsv').open(), delimiter='\t'))
    assert original['left_status'] == 'no_summary_row'
    assert original['left_translation_characters'] == ''
    assert 'mapping_status' not in original
    hashes = json.loads((output / 'mapping_stability_summary.json').read_text())['source_sha256']
    assert len(hashes) == 5


def test_empty_review_is_explicit(tmp_path):
    from test_review import fixture
    from phagevar.review import review_runs
    gb, left, right, ma, mb = fixture(tmp_path)
    report = review_runs(left, left, ma, ma, gb, tmp_path / 'review')
    assert report['mapping_stability']['rows'] == 0
    details = json.loads((tmp_path / 'review/mapping_stability_summary.json').read_text())
    assert details['status'] == 'no_review_rows'
    assert list(csv.DictReader((tmp_path / 'review/CDS_mapping_stability.tsv').open(), delimiter='\t')) == []


def test_changed_msa_cannot_attach_diagnostics(tmp_path):
    from test_review import fixture
    from phagevar.review import review_runs
    gb, left, right, ma, mb = fixture(tmp_path)
    out = tmp_path / 'review'
    summary = review_runs(left, right, ma, mb, gb, out)
    before = (out / 'CDS_mapping_stability.tsv').read_bytes()
    ma.write_text(ma.read_text() + '\n')
    with pytest.raises(ValueError, match='MSA changed'):
        write_mapping_review(ma, mb, gb, out / 'comparison', out, summary)
    assert (out / 'CDS_mapping_stability.tsv').read_bytes() == before


def test_ambiguity_is_literal_coordinate_agreement():
    f = SeqFeature(SimpleLocation(0, 3))
    a = trace('ANA', 'ANA')
    metrics = feature_metrics(f, a, a)
    assert metrics['same_query_coordinate'] == 3
    assert metrics['mapping_status'] == 'no_mapping_disagreement_under_tested_alignments'


def test_sensitivity_automatically_emits_mapping_report(tmp_path):
    pytest.importorskip('pywfa')
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from phagevar.alignment import sensitivity
    gb, fasta = tmp_path / 'ref.gbk', tmp_path / 'genomes.fa'
    ref = 'ATGAAACCCTAA'
    record = SeqRecord(Seq(ref), id='r', annotations={'molecule_type': 'DNA'})
    record.features = [SeqFeature(SimpleLocation(0, len(ref)), type='CDS', qualifiers={'locus_tag': ['x'], 'transl_table': ['11']})]
    SeqIO.write(record, gb, 'genbank')
    fasta.write_text('>r\n' + ref + '\n>q\nATGAGACCCTAA\n')
    result = sensitivity(fasta, gb, tmp_path / 'out', reference_id='r')
    assert result['comparison_performed']
    assert 'mapping_stability' in result['CDS_review']
    assert (tmp_path / 'out/comparison/CDS_mapping_stability.tsv').exists()
