from pathlib import Path
import csv,json
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,FeatureLocation,CompoundLocation
import pytest
from phagevar.database import build_database,search_database,verify_database,export_database


def source(path,ids=('R.1',),sequence='ATGAAATAA'):
 records=[]
 for name in ids:
  r=SeqRecord(Seq(sequence),id=name,description='Example phage complete genome',annotations={'molecule_type':'DNA','organism':'Example phage','topology':'circular'})
  r.features=[SeqFeature(FeatureLocation(0,len(sequence)),type='CDS',qualifiers={'locus_tag':['x'],'product':['portal% protein'],'translation':['MK']})]
  records.append(r)
 SeqIO.write(records,path,'genbank')


def manifest(path,rows):
 with path.open('w',newline='') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['genbank','record_id','is_phage','completeness','evidence']);w.writerows(rows)


def setup_db(tmp_path):
 source(tmp_path/'r.gbk',('R.1','S.1'))
 manifest(tmp_path/'m.tsv',[['r.gbk','R.1','yes','complete','curated test declaration'],['r.gbk','S.1','yes','complete','curated test declaration']])
 build_database(tmp_path/'m.tsv',tmp_path/'db')
 return tmp_path/'db'


def test_build_search_duplicate_sequences_and_verify(tmp_path):
 db=setup_db(tmp_path)
 m=json.loads((db/'database_manifest.json').read_text())
 assert (m['records_accepted'],m['distinct_genome_sequences'])==(2,1)
 assert search_database(db,'r.1')['total_matches']==1
 assert search_database(db,'portal%')['total_matches']==2
 assert search_database(db,'nothing')['returned']==0
 assert verify_database(db)['status']=='verified'
 assert (db/'catalog.tsv').exists()


def test_explicit_declarations_required_no_topology_shortcuts(tmp_path):
 source(tmp_path/'r.gbk',('A','B','C','D'))
 manifest(tmp_path/'m.tsv',[['r.gbk','A','unknown','complete','circular is insufficient'],['r.gbk','B','yes','partial','partial record'],['r.gbk','C','yes','complete',''],['r.gbk','D','yes','complete','record/source curation']])
 r=build_database(tmp_path/'m.tsv',tmp_path/'db')
 assert r['records_accepted']==1 and r['records_rejected']==3
 assert search_database(tmp_path/'db')['records'][0]['record_id']=='D'


def test_duplicate_ids_and_bad_schema_rejected_atomically(tmp_path):
 source(tmp_path/'r.gbk')
 manifest(tmp_path/'m.tsv',[['r.gbk','R.1','yes','complete','x']]*2)
 with pytest.raises(ValueError,match='unique'):build_database(tmp_path/'m.tsv',tmp_path/'db')
 assert not (tmp_path/'db').exists()
 (tmp_path/'m.tsv').write_text('genbank\trecord_id\n')
 with pytest.raises(ValueError,match='requires'):build_database(tmp_path/'m.tsv',tmp_path/'db')


def test_missing_sources_are_audited_and_zero_accepted_is_explicit(tmp_path):
 manifest(tmp_path/'m.tsv',[['absent.gbk','R.1','yes','complete','x']])
 r=build_database(tmp_path/'m.tsv',tmp_path/'db')
 assert r['records_accepted']==0 and r['records_rejected']==1
 assert search_database(tmp_path/'db')['total_matches']==0
 assert 'absent.gbk' in (tmp_path/'db/rejected_records.tsv').read_text()


def test_export_and_integrity_failure(tmp_path):
 db=setup_db(tmp_path)
 result=export_database(db,['S.1'],tmp_path/'selected')
 assert result['record_ids']==['S.1']
 assert (tmp_path/'selected/reference.genbank').exists()
 r=SeqIO.read(tmp_path/'selected/genomes.fasta','fasta');assert r.id=='S.1'
 with (tmp_path/'selected/selection.tsv').open() as f:row=next(csv.DictReader(f,delimiter='\t'))
 stored=SeqIO.read(tmp_path/'selected'/row['record_genbank'],'genbank')
 assert stored.features[0].qualifiers['product']==['portal% protein']
 (db/row['record_genbank']).write_text('corrupted')
 assert verify_database(db)['status']=='failed'
 with pytest.raises(ValueError,match='checksum'):export_database(db,['S.1'],tmp_path/'bad')
 assert not (tmp_path/'bad').exists()


def test_unknown_selection_and_existing_output_not_modified(tmp_path):
 db=setup_db(tmp_path)
 with pytest.raises(ValueError,match='not found'):export_database(db,['absent'],tmp_path/'bad')
 assert not (tmp_path/'bad').exists()
 with pytest.raises(ValueError,match='distinct'):export_database(db,['R.1','R.1'],tmp_path/'bad')
 (tmp_path/'occupied').mkdir();(tmp_path/'occupied/user.txt').write_text('keep')
 with pytest.raises(ValueError,match='new export'):export_database(db,['R.1'],tmp_path/'occupied')
 assert (tmp_path/'occupied/user.txt').read_text()=='keep'


def test_missing_cds_and_ambiguous_genomes_are_identified(tmp_path):
 r=SeqRecord(Seq('ACNT'),id='x',annotations={'molecule_type':'DNA'})
 SeqIO.write(r,tmp_path/'r.gbk','genbank')
 manifest(tmp_path/'m.tsv',[['r.gbk','x','yes','complete','source declaration only']])
 out=build_database(tmp_path/'m.tsv',tmp_path/'db')
 assert out['records_without_CDS']==1
 row=search_database(tmp_path/'db')['records'][0]
 assert row['ambiguous_bases']==1
 assert search_database(tmp_path/'db',min_cds=1)['total_matches']==0


def test_sql_and_wildcards_are_literal_and_limits_checked(tmp_path):
 db=setup_db(tmp_path)
 assert search_database(db,"' OR 1=1 --")['returned']==0
 assert search_database(db,'_')['returned']==0
 assert search_database(db,'%',limit=1)['total_matches']==2
 with pytest.raises(ValueError):search_database(db,limit=0)


def test_index_corruption_rejected(tmp_path):
 db=setup_db(tmp_path)
 with (db/'catalog.sqlite').open('ab') as f:f.write(b'tamper')
 with pytest.raises(ValueError,match='index checksum'):search_database(db)


def test_cli_database_workflow(tmp_path,monkeypatch,capsys):
 from phagevar.cli import main
 source(tmp_path/'r.gbk');manifest(tmp_path/'m.tsv',[['r.gbk','R.1','yes','complete','curated']])
 monkeypatch.setattr('sys.argv',['phagevar','db-build','--manifest',str(tmp_path/'m.tsv'),'--outdir',str(tmp_path/'db')]);assert main()==0
 assert json.loads(capsys.readouterr().out)['records_accepted']==1
 monkeypatch.setattr('sys.argv',['phagevar','db-search','--database',str(tmp_path/'db'),'--query','R.1','--out',str(tmp_path/'hits.tsv')]);assert main()==0
 assert (tmp_path/'hits.tsv').exists()
 monkeypatch.setattr('sys.argv',['phagevar','db-verify','--database',str(tmp_path/'db')]);assert main()==0
 monkeypatch.setattr('sys.argv',['phagevar','db-export','--database',str(tmp_path/'db'),'--ids','R.1','--outdir',str(tmp_path/'export')]);assert main()==0


def test_compound_locations_and_translation_preserved(tmp_path):
 r=SeqRecord(Seq('AAATAAATG'),id='circular',annotations={'molecule_type':'DNA','topology':'circular'})
 r.features=[SeqFeature(CompoundLocation([FeatureLocation(6,9,strand=1),FeatureLocation(0,6,strand=1)]),type='CDS',qualifiers={'locus_tag':['wrap'],'translation':['MK'],'transl_table':['11']})]
 SeqIO.write(r,tmp_path/'r.gbk','genbank')
 manifest(tmp_path/'m.tsv',[['r.gbk','circular','yes','complete','explicit source declaration']])
 build_database(tmp_path/'m.tsv',tmp_path/'db');export_database(tmp_path/'db',['circular'],tmp_path/'out')
 after=SeqIO.read(tmp_path/'out/reference.genbank','genbank')
 assert after.features[0].location==r.features[0].location
 assert after.features[0].qualifiers==r.features[0].qualifiers
 assert after.features[0].extract(after.seq)==r.features[0].extract(r.seq)


def test_record_path_cannot_escape(tmp_path):
 from phagevar.database import checked_file
 with pytest.raises(ValueError,match='relative'):checked_file(tmp_path,'../outside','fake')
