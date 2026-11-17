import csv,json
from pathlib import Path
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,FeatureLocation
from phagevar.core import analyze
from phagevar.reporting import summarize,_md


def fixture(tmp):
 ref='ATGAAACCCGGGTAA';gb=tmp/'ref.gbk';msa=tmp/'msa.fasta'
 r=SeqRecord(Seq(ref),id='r',annotations={'molecule_type':'DNA'})
 r.features=[SeqFeature(FeatureLocation(a,15),type='CDS',qualifiers={'locus_tag':[fid],'gene':['shared'],'transl_table':['11']}) for a,fid in [(0,'a'),(3,'b')]]
 SeqIO.write(r,gb,'genbank')
 msa.write_text('>r\n'+ref+'\n>q1\n'+ref[:3]+'C'+ref[4:]+'\n>q2\n'+ref[:3]+'C'+ref[4:]+'\n>q3\n'+ref[:3]+'G'+ref[4:]+'\n>q4\n'+ref+'\n')
 out=tmp/'run';analyze(msa,gb,out,'r');return out,msa,gb


def test_count_units_and_overlaps_are_not_mutations(tmp_path):
 out,msa,gb=fixture(tmp_path);report=summarize(out,msa,gb,tmp_path/'summary');m=report['metrics']
 assert m['query_records']==4 and m['SNV_calls']==3
 assert m['distinct_SNV_reference_sites']==1 and m['distinct_SNV_site_alleles']==2
 assert m['distinct_normalized_sequence_alleles']==2
 assert m['independent_effect_rows']==m['combined_sample_CDS_rows']==6
 assert m['distinct_reported_CDS_features']==2 and m['distinct_reported_gene_labels']==1
 with (tmp_path/'summary/sample_summary.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
 assert next(r for r in rows if r['sample']=='q4')['total_events']=='0'
 assert (out/'run_summary.md').exists() # generated automatically
 assert json.loads((out/'run_manifest.json').read_text())['readable_summary']['samples']=='sample_summary.tsv'


def test_repeat_normalization_and_raw_deletion_position_union(tmp_path):
 gb=tmp_path/'r.gbk';msa=tmp_path/'m.fasta'
 SeqIO.write(SeqRecord(Seq('CAAAG'),id='r',annotations={'molecule_type':'DNA'}),gb,'genbank')
 msa.write_text('>r\nCAAA-G\n>d1\nC-AA-G\n>d2\nCA-A-G\n>i\nCAAATG\n')
 analyze(msa,gb,tmp_path/'run','r')
 m=json.loads((tmp_path/'run/run_summary.json').read_text())['metrics']
 assert m['sample_event_records']==3 and m['distinct_normalized_sequence_alleles']==2
 assert m['deletion_event_records']==2 and m['distinct_deleted_reference_positions']==2
 assert m['deleted_reference_bases_across_calls']==2
 assert m['insertion_event_records']==m['distinct_insertion_anchors']==m['inserted_query_bases_across_calls']==1
 assert m['events_without_reported_CDS_effect']==3 and m['combined_sample_CDS_rows']==0


def test_ambiguous_reference_not_reported_as_reconstructed_truth(tmp_path):
 gb=tmp_path/'r.gbk';msa=tmp_path/'m.fasta'
 SeqIO.write(SeqRecord(Seq('ATGNAATAA'),id='r',annotations={'molecule_type':'DNA'}),gb,'genbank')
 msa.write_text('>r\nATGNAATAA\n>q\nATGAAATAA\n')
 analyze(msa,gb,tmp_path/'run','r')
 report=json.loads((tmp_path/'run/run_summary.json').read_text())
 assert report['reference_ambiguous_bases']==1 and report['metrics']['sample_event_records']==0
 assert report['haplotype_audit_status_counts']=={'not_evaluated_ambiguous_input':1}


def test_stale_counts_and_wrong_input_fail_without_partial_summary(tmp_path):
 out,msa,gb=fixture(tmp_path)
 other=tmp_path/'other.gbk';other.write_text(gb.read_text()+'\n')
 with pytest.raises(ValueError,match='exact analyzed GenBank'):summarize(out,msa,other,tmp_path/'wrong')
 assert not (tmp_path/'wrong').exists()
 path=out/'counts.json';counts=json.loads(path.read_text());counts['variant_calls']+=1;path.write_text(json.dumps(counts))
 with pytest.raises(ValueError,match='counts do not match'):summarize(out,msa,gb,tmp_path/'stale')
 assert not (tmp_path/'stale').exists()


def test_summary_is_readonly_and_existing_outputs_preserved(tmp_path):
 import hashlib
 out,msa,gb=fixture(tmp_path)
 before={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in out.iterdir() if p.is_file()}
 summarize(out,msa,gb,tmp_path/'summary')
 assert before=={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in out.iterdir() if p.is_file()}
 with pytest.raises(ValueError,match='fresh'):summarize(out,msa,gb,tmp_path/'summary')


def test_tree_context_does_not_change_count_units(tmp_path):
 out,msa,gb=fixture(tmp_path);tree=tmp_path/'tree.nwk';tree.write_text('(r:1,q1:1,q2:1,q3:1,q4:1);')
 analyze(msa,gb,tmp_path/'tree_run','r',tree=tree,tree_rooting='as-provided')
 a=json.loads((out/'run_summary.json').read_text());b=json.loads((tmp_path/'tree_run/run_summary.json').read_text())
 assert a['metrics']==b['metrics'] and b['optional_tree']['rooting_mode']=='as-provided'
 assert 'No ancestral or directed branch mutations' in (tmp_path/'tree_run/run_summary.md').read_text()


def test_cli_summary_and_markdown_cells(tmp_path,monkeypatch,capsys):
 from phagevar.cli import main
 out,msa,gb=fixture(tmp_path)
 monkeypatch.setattr('sys.argv',['phagevar','summarize','--run',str(out),'--msa',str(msa),'--genbank',str(gb),'--outdir',str(tmp_path/'summary')])
 assert main()==0 and json.loads(capsys.readouterr().out)['metrics']['SNV_calls']==3
 assert _md('x|<tag>\ny')=='x&#124;&lt;tag&gt; y'
