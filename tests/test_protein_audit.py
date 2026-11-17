import csv,json
import pytest
from phagevar.protein_audit import describe,observe,write_audit


def source(ref='MAA*',alt='MTA*',status='evaluated',term='protein_altering_variant'):
 return {'sample':'q','feature_id':'g','interpretation_status':status,'term':term,'protein_ref':ref,'protein_alt':alt,'warning':'original warning'}


@pytest.mark.parametrize('protein,index,prefix,state,internal',[
 ('MAA*',4,'MAA','terminal_stop_observed',False),
 ('MA*AA*',3,'MA','internal_stop_observed',True),
 ('MAAA','', 'MAAA','no_stop_observed',False),
 ('','', '', 'empty_translation',False),
 ('*',1,'','terminal_stop_observed',False),
 ('*AAA',1,'','internal_stop_observed',True)])
def test_stop_observations(protein,index,prefix,state,internal):
 row=describe(protein)
 assert row['first_stop_translation_index_1based']==index
 assert row['prefix_before_stop']==prefix and row['prefix_characters']==len(prefix)
 assert row['stop_state']==state and row['internal_stop_observed']==internal


def test_restored_frame_internal_stop_retains_source_without_stop_gain_inference():
 original=source('MAAAAA*','MA*AAA*',term='frameshift_with_net_frame_restored&protein_altering_variant')
 before=original.copy();row=observe(original)
 assert row['frame_restored_with_internal_stop'] and row['frame_restored_translation_differs']
 assert row['alternate_first_stop_translation_index_1based']==3
 assert row['source_term']==before['term'] and original==before and 'stop_gained' not in row['source_term']
 assert row['source_warning']=='original warning'


def test_equal_prefix_does_not_imply_equal_full_translation():
 row=observe(source('MA*AAA*','MA*CCC*'))
 assert row['reported_prefixes_equal'] and not row['reported_full_translations_equal']
 assert not row['net_frame_restoration_reported'] # net offset is not inferred


def test_existing_reference_stop_is_not_claimed_to_be_new():
 row=observe(source('MA*AA*','MA*AA*',term='frameshift_with_net_frame_restored'))
 assert row['frame_restored_with_internal_stop'] and row['reported_full_translations_equal']
 assert not row['frame_restored_translation_differs']


def test_unresolved_blanks_are_not_observed_empty_proteins():
 row=observe(source('','','reference_ambiguous_sequence','unresolved'))
 for field in ['reported_prefixes_equal','alternate_internal_stop_observed','alternate_translation_characters','net_frame_restoration_reported']:
  assert row[field]==''
 assert row['observation_status']=='unavailable_source_interpretation'


def test_evaluated_zero_length_alternate_remains_observed_projection():
 row=observe(source('MA*','',term='feature_ablation'))
 assert row['alternate_translation_characters']==0 and row['alternate_stop_state']=='empty_translation'
 assert row['reported_full_translations_equal'] is False


def test_empty_audit_retains_headers_and_zero_counts(tmp_path):
 rows,summary=write_audit([],tmp_path/'audit.tsv')
 assert rows==[] and summary['rows']==0
 assert (tmp_path/'audit.tsv').read_text().startswith('sample\tfeature_id\t')


def test_summary_integration(tmp_path):
 from test_reporting import fixture
 from phagevar.reporting import summarize
 out,msa,gb=fixture(tmp_path)
 report=summarize(out,msa,gb,tmp_path/'summary')
 assert report['protein_translation_audit']['rows']==6
 assert (out/'CDS_translation_audit.tsv').exists()
 assert json.loads((out/'run_manifest.json').read_text())['readable_summary']['CDS_translations']=='CDS_translation_audit.tsv'
 with (tmp_path/'summary/sample_summary.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
 assert 'combined_CDS_internal_stop_rows' in rows[0]
 assert '## Reported protein translations' in (tmp_path/'summary/run_summary.md').read_text()
