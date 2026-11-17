from pathlib import Path
import json,zipfile,stat
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from phagevar.ncbi_import import import_dataset
from phagevar.database import search_database,verify_database,build_database

A='GCA_000000001.1';B='GCA_000000002.1'


def dataset(path,level_b='Chromosome',multi=False,duplicate=False):
 data=path/'ncbi_dataset/data';data.mkdir(parents=True)
 rows=[]
 for assembly,level,ident in [(A,'Complete Genome','R.1'),(B,level_b,'R.1' if duplicate else 'S.1')]:
  d=data/assembly;d.mkdir()
  r=SeqRecord(Seq('ATGAAATAA'),id=ident,description='Example complete genome',annotations={'molecule_type':'DNA'})
  records=[r,SeqRecord(Seq('ACGT'),id='segment',annotations={'molecule_type':'DNA'})] if multi and assembly==A else [r]
  SeqIO.write(records,d/'genomic.gbff','genbank')
  rows.append({'accession':assembly,'assemblyInfo':{'assemblyLevel':level}})
 (data/'assembly_data_report.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in rows))
 return path


def archive(source,path):
 with zipfile.ZipFile(path,'w') as z:
  for p in source.rglob('*'):
   if p.is_file():z.write(p,str(p.relative_to(source)))
 return path


def test_archive_and_directory_parity_and_portable_manifest(tmp_path):
 source=dataset(tmp_path/'input');z=archive(source,tmp_path/'p.zip')
 a=import_dataset(source,tmp_path/'a','explicit curated test phage scope',declare_all_phages=True)
 b=import_dataset(z,tmp_path/'b','explicit curated test phage scope',declare_all_phages=True)
 assert a['records_accepted']==b['records_accepted']==1
 assert b['assembly_status_counts']=={'accepted':1,'assembly_not_labelled_complete_genome':1}
 assert search_database(tmp_path/'a')['records']==search_database(tmp_path/'b')['records']
 assert verify_database(tmp_path/'b')['status']=='verified'
 # Rebuild succeeds with only the portable importer payload and generated manifest.
 rebuilt=build_database(tmp_path/'b/import_manifest.tsv',tmp_path/'rebuilt')
 assert rebuilt['records_accepted']==1


def test_explicit_phage_scope_not_inferred(tmp_path):
 source=dataset(tmp_path/'input',level_b='Complete Genome')
 with pytest.raises(ValueError,match='exactly one'):import_dataset(source,tmp_path/'x','evidence')
 selected=tmp_path/'ids.txt';selected.write_text(B+'\n')
 r=import_dataset(source,tmp_path/'db','curator scope list',phage_assemblies=selected)
 assert r['assembly_status_counts']=={'outside_declared_phage_scope':1,'accepted':1}
 assert search_database(tmp_path/'db')['records'][0]['record_id']=='S.1'
 assert not (tmp_path/'db/source_inputs'/A/'genomic.gbff').exists()


def test_unknown_selected_ids_rejected_atomically(tmp_path):
 source=dataset(tmp_path/'input');ids=tmp_path/'ids';ids.write_text('GCA_999999999.1\n')
 with pytest.raises(ValueError,match='absent'):import_dataset(source,tmp_path/'db','x',phage_assemblies=ids)
 assert not (tmp_path/'db').exists()


def test_multirecord_complete_assembly_not_inherited(tmp_path):
 source=dataset(tmp_path/'input',multi=True)
 r=import_dataset(source,tmp_path/'db','curated scope',declare_all_phages=True)
 assert r['records_accepted']==0
 assert r['assembly_status_counts']['multi_or_zero_record_genbank_review']==1
 assert (tmp_path/'db/source_inputs'/A/'genomic.gbff').exists()


def test_missing_genbank_is_audited(tmp_path):
 source=dataset(tmp_path/'input')
 (source/'ncbi_dataset/data'/A/'genomic.gbff').unlink()
 r=import_dataset(source,tmp_path/'db','curated',declare_all_phages=True)
 assert r['assembly_status_counts']['missing_genbank']==1


def test_duplicate_record_ids_do_not_choose_annotation(tmp_path):
 source=dataset(tmp_path/'input',level_b='Complete Genome',duplicate=True)
 with pytest.raises(ValueError,match='Duplicate GenBank'):import_dataset(source,tmp_path/'db','x',declare_all_phages=True)
 assert not (tmp_path/'db').exists()


@pytest.mark.parametrize('member',['../escape','/absolute','C:\\escape'])
def test_unsafe_zip_members_rejected(tmp_path,member):
 p=tmp_path/'bad.zip'
 with zipfile.ZipFile(p,'w') as z:z.writestr(member,'not data')
 with pytest.raises(ValueError,match='Unsafe'):import_dataset(p,tmp_path/'db','x',declare_all_phages=True)
 assert not (tmp_path/'db').exists()


def test_zip_symlink_and_size_limit_rejected(tmp_path):
 p=tmp_path/'bad.zip'
 with zipfile.ZipFile(p,'w') as z:
  i=zipfile.ZipInfo('symlink');i.create_system=3;i.external_attr=(stat.S_IFLNK|0o777)<<16;z.writestr(i,'elsewhere')
 with pytest.raises(ValueError,match='symlink'):import_dataset(p,tmp_path/'db','x',declare_all_phages=True)
 source=dataset(tmp_path/'input');p=archive(source,tmp_path/'valid.zip')
 with pytest.raises(ValueError,match='limit'):import_dataset(p,tmp_path/'db','x',declare_all_phages=True,max_bytes=1)


def test_provenance_change_detected(tmp_path):
 source=dataset(tmp_path/'input')
 import_dataset(source,tmp_path/'db','x',declare_all_phages=True)
 p=tmp_path/'db/source_inputs/assembly_data_report.jsonl';p.write_text(p.read_text()+'\n')
 r=verify_database(tmp_path/'db')
 assert r['status']=='failed' and any('provenance' in issue for issue in r['issues'])


def test_malformed_metadata_and_existing_output(tmp_path):
 source=dataset(tmp_path/'input');out=tmp_path/'out';out.mkdir();(out/'user.txt').write_text('keep')
 with pytest.raises(ValueError,match='new import'):import_dataset(source,out,'x',declare_all_phages=True)
 assert (out/'user.txt').read_text()=='keep'
 p=source/'ncbi_dataset/data/assembly_data_report.jsonl';p.write_text('{bad json\n')
 with pytest.raises(ValueError,match='Invalid metadata JSON'):import_dataset(source,tmp_path/'db','x',declare_all_phages=True)


def test_cli_import(tmp_path,monkeypatch,capsys):
 from phagevar.cli import main
 source=dataset(tmp_path/'input');p=archive(source,tmp_path/'p.zip')
 monkeypatch.setattr('sys.argv',['phagevar','db-import-ncbi','--dataset',str(p),'--declare-all-phages','--phage-evidence','curated test set','--outdir',str(tmp_path/'db')])
 assert main()==0
 assert json.loads(capsys.readouterr().out)['records_accepted']==1
