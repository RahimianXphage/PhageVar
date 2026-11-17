import csv,json
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,FeatureLocation,CompoundLocation
from phagevar.core import analyze
from phagevar.review import review_runs,_first_difference,_relation

def fixture(tmp):
 gb=tmp/'r.gbk';r=SeqRecord(Seq('AAAAAATAA'),id='r',annotations={'molecule_type':'DNA'})
 r.features=[SeqFeature(FeatureLocation(3,9),type='CDS',qualifiers={'locus_tag':['x'],'transl_table':['11']})]
 SeqIO.write(r,gb,'genbank');runs=[]
 for label,query in [('a','-AAAAATAA'),('b','AAAAA-TAA')]:
  msa=tmp/f'{label}.fa';msa.write_text(f'>r\n{r.seq}\n>q\n{query}\n');out=tmp/label
  analyze(msa,gb,out,'r');runs.extend([out,msa])
 return gb,runs[0],runs[2],runs[1],runs[3]

def test_absent_summary_and_exact_event_trace(tmp_path):
 gb,left,right,ma,mb=fixture(tmp_path);report=review_runs(left,right,ma,mb,gb,tmp_path/'review')
 assert report['comparison_status_counts']=={'CDS_summary_presence_disagreement':1}
 with (tmp_path/'review/CDS_review.tsv').open() as f:row=next(csv.DictReader(f,delimiter='\t'))
 assert row['left_event_count']==row['left_translation_characters']==''
 assert row['right_event_count']=='1' and row['boundary_precision']=='exact'
 assert json.loads(row['segments_1based_inclusive_json'])==[{'start':4,'end':9,'strand':1}]
 with (tmp_path/'review/CDS_event_review.tsv').open() as f:ev=next(csv.DictReader(f,delimiter='\t'))
 assert ev['variant_id']=='PV00000001' and ev['side']=='right'
 assert ev['reference_position_1based']=='6' and ev['source_review_status']=='CDS_boundary_representation_review'
 assert report['event_feature_rows']==1

def test_wrong_annotation_rolls_back_review(tmp_path):
 gb,left,right,ma,mb=fixture(tmp_path);wrong=tmp_path/'other.gbk';wrong.write_text(gb.read_text()+'\n')
 with pytest.raises(ValueError,match='exact analyzed GenBank'):review_runs(left,right,ma,mb,wrong,tmp_path/'review')
 assert not (tmp_path/'review').exists()

def test_modified_run_hash_not_accepted(tmp_path):
 from phagevar.comparison import compare_runs
 from phagevar.review import write_review
 gb,left,right,ma,mb=fixture(tmp_path);compare_runs(left,right,ma,mb,tmp_path/'c')
 with (right/'consequences.tsv').open('a') as f:f.write('\n')
 with pytest.raises(ValueError,match='changed after comparison'):write_review(left,right,gb,tmp_path/'c',tmp_path/'review')

@pytest.mark.parametrize('left,right,expected',[('MA*','MA*',''),('MA*','MT*',2),('MA','MA*',3),('','A',1)])
def test_first_difference_translation_index(left,right,expected):
 assert _first_difference(left,right)==expected

def test_reverse_joined_and_reused_base_relations():
 f=SeqFeature(CompoundLocation([FeatureLocation(10,13,strand=-1),FeatureLocation(2,5,strand=-1)]),type='CDS')
 assert _relation({'class':'insertion','reference_position_1based':'12','ref':''},f)=='inside_one_CDS_segment'
 assert _relation({'class':'insertion','reference_position_1based':'10','ref':''},f)=='CDS_or_join_boundary'
 assert _relation({'class':'deletion','reference_position_1based':'4','ref':'AAAAAAA'},f)=='spans_CDS_or_excluded_bases'
 f=SeqFeature(CompoundLocation([FeatureLocation(0,3),FeatureLocation(2,5)]),type='CDS')
 assert _relation({'class':'deletion','reference_position_1based':'1','ref':'AAAAAA'},f)=='spans_CDS_or_excluded_bases'

def test_review_cli(tmp_path,monkeypatch,capsys):
 from phagevar.cli import main
 gb,left,right,ma,mb=fixture(tmp_path)
 monkeypatch.setattr('sys.argv',['phagevar','review','--left',str(left),'--right',str(right),'--left-msa',str(ma),'--right-msa',str(mb),'--genbank',str(gb),'--outdir',str(tmp_path/'r')])
 assert main()==0
 assert json.loads(capsys.readouterr().out)['review_rows']==1

def test_missing_trace_columns_raise_clear_error_without_publishing(tmp_path):
 gb,left,right,ma,mb=fixture(tmp_path)
 path=right/'consequences.tsv'
 with path.open() as f:reader=csv.DictReader(f,delimiter='\t');fields=[k for k in reader.fieldnames if k!='variant_ids'];rows=list(reader)
 with path.open('w') as f:
  writer=csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='ignore');writer.writeheader();writer.writerows(rows)
 with pytest.raises(ValueError,match='Missing review source columns'):
  review_runs(left,right,ma,mb,gb,tmp_path/'review')
 assert not (tmp_path/'review').exists()
