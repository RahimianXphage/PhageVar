import random
import pytest
from phagevar.local_support import region_metrics,mapping,index_words,window_columns

def sequence(n=200):
 rng=random.Random(123);return ''.join(rng.choice('ACGT') for _ in range(n))

def test_identical_unique_flanks_and_coverage():
 ref=sequence();row,anchors=region_metrics(ref,ref,ref,ref,ref,ref,71,90,11,30)
 assert row['ordered_shared_flanking_anchors']
 assert row['focus_exact_seed_reference_coverage_fraction']==1
 assert row['focus_different_mapping_or_gap']==0
 assert row['reference_between_anchors_bp']==row['query_between_anchors_bp']==20
 assert anchors

def test_insertion_preserves_mapping_and_changes_bracket_span():
 ref=sequence();query=ref[:80]+'GGGA'+ref[80:];aligned=ref[:80]+'----'+ref[80:]
 row,_=region_metrics(ref,query,aligned,query,aligned,query,71,90,11,30)
 assert row['reference_between_anchors_bp']==20 and row['query_between_anchors_bp']==24
 assert row['left_inserted_query_bases_after_focus_anchors']==4
 assert mapping(aligned,query)[80]==84

def test_repeat_shift_not_resolved_by_gap_count():
 ref='CGAAAAAATG';a='CG-AAAAATG';b='CGAAAAA-TG';query=a.replace('-','')
 row,_=region_metrics(ref,query,ref,a,ref,b,3,8,3,2)
 assert row['focus_different_mapping_or_gap']==6
 assert row['left_deleted_reference_bases']==row['right_deleted_reference_bases']==1
 assert row['focus_orientation_exclusive_forward_seeds']==0
 assert not row['ordered_shared_flanking_anchors']

def test_reverse_seeds_without_automatic_reversal():
 from Bio.Seq import Seq
 ref=sequence();query=str(Seq(ref).reverse_complement())
 row,_=region_metrics(ref,query,ref,query,ref,query,71,90,11,30)
 assert row['window_reverse_unique_per_orientation_seeds']>0
 assert not row['ordered_shared_flanking_anchors']

def test_ambiguous_and_repeated_words():
 assert 'AAN' not in index_words('AAANAAA',3)
 assert len(index_words('AAAAAA',3)['AAA'])==4

@pytest.mark.parametrize('start,end,k,flank',[(0,5,3,1),(1,201,3,1),(10,5,3,1),(1,5,0,1),(1,5,3,-1)])
def test_invalid_parameters(start,end,k,flank):
 ref=sequence()
 with pytest.raises(ValueError):region_metrics(ref,ref,ref,ref,ref,ref,start,end,k,flank)

def test_literal_genome_mismatch_rejected():
 ref=sequence()
 with pytest.raises(ValueError,match='literal genome'):region_metrics(ref,ref,ref,ref,ref,ref[:-1]+'-',71,90)

def test_window_columns_terminal_insertions():
 assert window_columns('--AC-GT--',0,4)==list(range(9))
 assert window_columns('--AC-GT--',1,3)==[3,4,5]
 with pytest.raises(ValueError):window_columns('ACGT',2,1)


def local_inputs(tmp):
 from Bio import SeqIO
 from Bio.Seq import Seq
 from Bio.SeqRecord import SeqRecord
 ref=sequence();gb=tmp/'ref.gbk';msa=tmp/'a.fasta'
 SeqIO.write(SeqRecord(Seq(ref),id='r',annotations={'molecule_type':'DNA'}),gb,'genbank')
 msa.write_text('>r\n'+ref+'\n>q\n'+ref+'\n')
 return msa,gb


def test_auto_review_keeps_reverse_join_parts_separate_and_skips_fuzzy(tmp_path):
 import json,csv
 from phagevar.boundaries import write_table
 from phagevar.local_support import from_review
 msa,gb=local_inputs(tmp_path);review=tmp_path/'review';review.mkdir()
 records=[{'sample':'q','feature_id':'joined','boundary_precision':'exact','segments_1based_inclusive_json':json.dumps([{'start':80,'end':90,'strand':-1},{'start':30,'end':40,'strand':-1}])},
          {'sample':'q','feature_id':'partial','boundary_precision':'fuzzy','segments_1based_inclusive_json':'[]'}]
 write_table(review/'CDS_review.tsv',list(records[0]),records);before=(review/'CDS_review.tsv').read_bytes()
 report=from_review(msa,msa,gb,'r',review,tmp_path/'out',30)
 assert report['regions']==2 and report['metric_rows']==4 and report['skipped_feature_rows']==1
 with (tmp_path/'out/regions.tsv').open() as f:regions=list(csv.DictReader(f,delimiter='\t'))
 assert [(r['start'],r['end']) for r in regions]==[('80','90'),('30','40')]
 assert (review/'CDS_review.tsv').read_bytes()==before


def test_empty_review_is_explicit_without_false_quality_claim(tmp_path):
 from phagevar.boundaries import write_table
 from phagevar.local_support import from_review
 msa,gb=local_inputs(tmp_path);review=tmp_path/'review';review.mkdir()
 write_table(review/'CDS_review.tsv',['sample','feature_id','boundary_precision','segments_1based_inclusive_json'],[])
 result=from_review(msa,msa,gb,'r',review,tmp_path/'out')
 assert result['status']=='no_eligible_review_regions' and result['regions']==0
 assert not (tmp_path/'out/local_metrics.tsv').exists()


def test_review_integration_preserves_original_tables(tmp_path):
 from test_review import fixture
 from phagevar.review import review_runs
 gb,left,right,ma,mb=fixture(tmp_path)
 before=(right/'consequences.tsv').read_bytes()
 result=review_runs(left,right,ma,mb,gb,tmp_path/'out',local_anchors=True)
 assert result['local_anchor_audit']['regions']==1
 assert (tmp_path/'out/local_anchors/local_metrics.tsv').exists()
 assert (right/'consequences.tsv').read_bytes()==before


def test_sensitivity_opt_in_retains_unresolved_prediction(tmp_path):
 pytest.importorskip('pywfa')
 from test_alignment import inputs
 from Bio.SeqFeature import SeqFeature,FeatureLocation
 from phagevar.alignment import sensitivity
 feature=SeqFeature(FeatureLocation(3,9),type='CDS',qualifiers={'locus_tag':['x'],'transl_table':['11']})
 fasta,gb=inputs(tmp_path,query='ATGTAAATAA',features=[feature])
 report=sensitivity(fasta,gb,tmp_path/'out','r',local_anchors=True)
 assert report['CDS_review']['local_anchor_audit']['regions']==1
 assert report['CDS_status_counts']=={'unresolved':1}
 assert (tmp_path/'out/comparison/local_anchors/audit_summary.json').exists()
 assert 'local_anchors' in (tmp_path/'out/SHA256SUMS.txt').read_text()


def test_local_cli_and_invalid_regions_rollback(tmp_path,monkeypatch,capsys):
 import json
 from phagevar.cli import main
 msa,gb=local_inputs(tmp_path);regions=tmp_path/'regions.tsv'
 regions.write_text('sample\tregion\tstart\tend\nq\tlocal\t71\t90\n')
 args=['phagevar','local-audit','--left-msa',str(msa),'--right-msa',str(msa),'--genbank',str(gb),'--reference-id','r','--regions',str(regions),'--outdir',str(tmp_path/'out')]
 monkeypatch.setattr('sys.argv',args);assert main()==0
 assert json.loads(capsys.readouterr().out)['regions']==1
 args[-1]=str(tmp_path/'failed');regions.write_text('sample\tregion\tstart\tend\nq\tlocal\t0\t90\n')
 monkeypatch.setattr('sys.argv',args);assert main()==2
 assert not (tmp_path/'failed').exists()
 assert not list(tmp_path.glob('.phagevar-*'))


def test_local_audit_will_not_overwrite_existing_files(tmp_path):
 from phagevar.local_support import audit
 msa,gb=local_inputs(tmp_path);out=tmp_path/'out';out.mkdir();(out/'keep.txt').write_text('keep')
 with pytest.raises(ValueError,match='fresh'):
  audit(msa,msa,gb,'r',[{'sample':'q','region':'x','start':71,'end':90}],out)
 assert (out/'keep.txt').read_text()=='keep'
