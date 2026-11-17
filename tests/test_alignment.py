import builtins,csv,json
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,FeatureLocation
from phagevar import alignment as a

def inputs(tmp,reference='ATGAAATAA',query='ATGACATAA',features=()):
 fasta,gb=tmp/'genomes.fa',tmp/'reference.gbk'
 fasta.write_text(f'>r\n{reference}\n>q\n{query}\n')
 record=SeqRecord(Seq(reference),id='annotation',annotations={'molecule_type':'DNA'});record.features=list(features)
 SeqIO.write(record,gb,'genbank');return fasta,gb

@pytest.mark.parametrize('reference,query,score',[('AT','ACT',-8),('ACT','AT',-8),('ACCCGT','AGT',-12),('MACGT','AACGT',-4),('ACGT','TTACGTAA',-20)])
def test_global_path_and_literal_IUPAC(tmp_path,reference,query,score):
 pytest.importorskip('pywfa');fasta,gb=inputs(tmp_path,reference,query)
 result=a.align(fasta,gb,tmp_path/'out','r')
 assert result['alignments'][1]['score']==score
 seqs={r.id:str(r.seq).replace('-','') for r in SeqIO.parse(tmp_path/'out/alignment.fasta','fasta')}
 assert seqs=={'r':reference,'q':query}
 assert result['inputs']['genbank']['sha256']==a.digest(gb)

@pytest.mark.parametrize('query',['AT-G','AT?G','','ATUG'])
def test_bad_input_not_silently_repaired(tmp_path,query):
 fasta,gb=inputs(tmp_path,query=query)
 with pytest.raises(ValueError):a.align(fasta,gb,tmp_path/'out','r')
 assert not (tmp_path/'out').exists()

def test_duplicate_and_ambiguous_reference_ids(tmp_path):
 fasta,gb=inputs(tmp_path,query='ATGAAATAA')
 with pytest.raises(ValueError,match='ambiguous'):a._inputs(fasta,gb,None)
 assert a._inputs(fasta,gb,'r')[1]=='r'
 fasta.write_text('>r\nATGAAATAA\n>r\nATGAAATAA\n')
 with pytest.raises(ValueError,match='unique'):a._inputs(fasta,gb,'r')

@pytest.mark.parametrize('cigar',['1M','2M','0M1M','1S','1X','1M1I','2D'])
def test_invalid_cigar_is_rejected(cigar):
 if cigar=='1M':
  with pytest.raises(ValueError):a._project('AA','AA',cigar,a.PARAMETERS['A'])
 else:
  with pytest.raises(ValueError):a._project('A','A',cigar,a.PARAMETERS['A'])

def test_optional_import_is_lazy_and_actionable(monkeypatch):
 original=builtins.__import__
 def importing(name,*args,**kwargs):
  if name=='pywfa':raise ImportError('missing')
  return original(name,*args,**kwargs)
 monkeypatch.setattr(builtins,'__import__',importing)
 with pytest.raises(ValueError,match=r'phagevar\[alignment\]'):a._aligner_class()
 from phagevar.cli import main
 assert callable(main)

def test_existing_results_are_preserved(tmp_path):
 out=tmp_path/'out';out.mkdir();(out/'important.txt').write_text('keep')
 with pytest.raises(ValueError,match='fresh'):
  with a._output(out):pass
 assert (out/'important.txt').read_text()=='keep'

def test_native_failure_does_not_publish_partial_output(tmp_path,monkeypatch):
 fasta,gb=inputs(tmp_path)
 class Broken:
  def __init__(self,*args,**kwargs):pass
  def __call__(self,*args,**kwargs):self.status=-1
 monkeypatch.setattr(a,'_aligner_class',lambda:Broken)
 with pytest.raises(ValueError,match='alignment failed'):a.align(fasta,gb,tmp_path/'out','r')
 assert not (tmp_path/'out').exists()
 assert not list(tmp_path.glob('.phagevar-*'))

def test_sensitivity_does_not_clear_boundary_or_review_flags(tmp_path):
 pytest.importorskip('pywfa')
 feature=SeqFeature(FeatureLocation(3,9),type='CDS',qualifiers={'locus_tag':['x'],'transl_table':['11']})
 fasta,gb=inputs(tmp_path,query='ATGTAAATAA',features=[feature]);result=a.sensitivity(fasta,gb,tmp_path/'out','r')
 assert result['comparison_performed'] and not result['automatic_alignment_selection']
 with (tmp_path/'out/comparison/CDS_sensitivity.tsv').open() as f:row=next(csv.DictReader(f,delimiter='\t'))
 assert row['alignment_sensitivity']=='unresolved'
 assert row['left_status']=='boundary_insertion'
 with (tmp_path/'out/comparison/allele_sensitivity.tsv').open() as f:row=next(csv.DictReader(f,delimiter='\t'))
 assert row['alignment_sensitivity']=='agreement_under_tested_settings'
 assert row['left_source_review_statuses']=='reference_end_review'
 assert result['status']=='review_required'
 assert (tmp_path/'out/SHA256SUMS.txt').exists()

def test_blocked_qc_preserves_diagnostics_without_override(tmp_path,monkeypatch):
 pytest.importorskip('pywfa');from phagevar import msa_qc
 original=msa_qc.assess
 def blocked(*args,**kwargs):
  report=original(*args,**kwargs);report['status']='blocked';return report
 monkeypatch.setattr(msa_qc,'assess',blocked);fasta,gb=inputs(tmp_path)
 result=a.sensitivity(fasta,gb,tmp_path/'out','r')
 assert result['status']=='blocked' and not result['comparison_performed']
 assert (tmp_path/'out/A/preflight/msa_qc.json').exists()
 assert not (tmp_path/'out/A/analysis').exists()
 assert not (tmp_path/'out/comparison').exists()

def test_changed_cds_and_allele_statuses_are_retained(tmp_path):
 a.write_table(tmp_path/'allele_comparison.tsv',['comparison_status','left_source_review_statuses'],[{'comparison_status':'left_only','left_source_review_statuses':'reference_end_review'}])
 a.write_table(tmp_path/'CDS_comparison.tsv',['comparison_status'],[{'comparison_status':x} for x in ['protein_disagreement','same_protein_terms_differ','CDS_summary_presence_disagreement','unresolved_in_one_or_both_runs']])
 alleles,cds=a._sensitivity_tables(tmp_path)
 assert alleles[0]['alignment_sensitivity']=='alignment_sensitive'
 assert alleles[0]['left_source_review_statuses']=='reference_end_review'
 assert [r['alignment_sensitivity'] for r in cds]==['alignment_sensitive']*3+['unresolved']

def test_cli_alignment_and_blocked_exit(tmp_path,monkeypatch,capsys):
 from phagevar.cli import main
 pytest.importorskip('pywfa');fasta,gb=inputs(tmp_path)
 monkeypatch.setattr('sys.argv',['phagevar','align','--fasta',str(fasta),'--genbank',str(gb),'--reference-id','r','--outdir',str(tmp_path/'out')])
 assert main()==0
 assert json.loads(capsys.readouterr().out)['model']=='A'
 monkeypatch.setattr(a,'sensitivity',lambda *args,**kwargs:{'status':'blocked'})
 monkeypatch.setattr('sys.argv',['phagevar','sensitivity','--fasta',str(fasta),'--genbank',str(gb),'--outdir',str(tmp_path/'s')])
 assert main()==2

def test_identical_unambiguous_genomes_have_empty_sensitivity_tables(tmp_path):
 pytest.importorskip('pywfa')
 import random
 rng=random.Random(318);reference=''.join(rng.choice('ACGT') for _ in range(1600))
 fasta,gb=inputs(tmp_path,reference,reference)
 result=a.sensitivity(fasta,gb,tmp_path/'out','r')
 assert result['status']=='agreement_under_tested_settings'
 assert result['allele_status_counts']==result['CDS_status_counts']=={}
 assert result['comparison_summary']['query_samples']==1
 assert (tmp_path/'out/comparison/allele_sensitivity.tsv').read_text().startswith('sample\t')
