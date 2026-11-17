import json
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from phagevar.boundaries import terminal_overlap, audit, flag_variants, junction_review
from phagevar.core import analyze
from pathlib import Path


def write_ref(path,seq):
    r=SeqRecord(Seq(seq),id='ref',annotations={'molecule_type':'DNA'})
    SeqIO.write([r],path,'genbank')


def test_overlap_matches_bruteforce():
    import random
    random.seed(42)
    for n in range(2,80):
        s=''.join(random.choice('ACGTN') for _ in range(n))
        expected=max([0]+[k for k in range(1,n//2+1) if s[:k]==s[-k:] and set(s[:k])<=set('ACGT')])
        assert terminal_overlap(s,1)['length_bp']==expected
    assert terminal_overlap('ACGT'+'G'*40+'ACGT',4)['length_bp']==4
    assert terminal_overlap('N'*100,1)['length_bp']==0
    assert terminal_overlap('ACGT',20)['length_bp']==0
    with pytest.raises(ValueError):terminal_overlap('ACGT',0)


def test_extraction_orientation_and_mapping(tmp_path):
    gb=tmp_path/'ref.gbk';write_ref(gb,'AAGTCC')
    p=tmp_path/'parent.fa';p.write_text('>forward\nTTTAAGTCCGG\n>reverse\nCCGGACTTAAA\n')
    r=audit(gb,p)
    assert r['status']=='multiple_exact_matches_review'
    f,b=r['matches']
    assert (f['orientation'],f['parent_start'],f['parent_end'])==('+',4,9)
    assert (b['orientation'],b['parent_start'],b['parent_end'])==('-',3,8)
    assert b['parent_position_formula']=='9 - reference_position'
    assert audit(gb,p,'forward')['status']=='unique_exact_match'
    with pytest.raises(ValueError):audit(gb,p,'missing')
    with pytest.raises(ValueError):audit(gb,parent_id='forward')


def test_no_match_and_ambiguous_literal(tmp_path):
    gb=tmp_path/'ref.gbk';write_ref(gb,'AANCC')
    p=tmp_path/'p.fa';p.write_text('>p\nTAANCCG\n')
    assert audit(gb,p)['matches'][0]['ambiguous_reference_bases']==1
    assert audit(gb)['status']=='parent_not_supplied'
    p.write_text('>p\nTAAACCG\n')
    assert audit(gb,p)['status']=='no_exact_match_review'


def test_repeated_and_palindromic_matches_not_selected(tmp_path):
    gb=tmp_path/'ref.gbk';write_ref(gb,'ATAT')
    p=tmp_path/'p.fa';p.write_text('>p\nATATAT\n')
    r=audit(gb,p)
    assert len(r['matches'])==4
    assert r['status']=='multiple_exact_matches_review'


def test_end_deletion_span_and_insertion_anchor():
    def v(kind,p,ref):return dict(variant_id='x',sample='s',reference_position_1based=p,ref=ref,**{'class':kind})
    rows=flag_variants([v('deletion',85,'A'*10),v('insertion',90,''),v('SNV',50,'A'),v('insertion',0,'')],100,10)
    assert [r['end'] for r in rows]==['right','right','','left']
    with pytest.raises(ValueError):flag_variants([],100,0)


def test_junction_indels_and_continuity(tmp_path):
    msa=tmp_path/'m.fa';msa.write_text('>r\nAAC-CGG\n>q\nAATTCGG\n')
    orig=tmp_path/'o.fa';orig.write_text('>q\nCCGAATTAA\n')
    r=junction_review(msa,'r',3,4,orig)
    q=r['samples'][0]
    assert (q['interval_sequence'],q['definite_substitutions'],q['inserted_bases'])==('TTC',1,1)
    assert q['original_window_continuity']=='contiguous_reverse'
    with pytest.raises(ValueError):junction_review(msa,'r',0,2)
    with pytest.raises(ValueError):junction_review(msa,'missing',1,2)


def test_junction_missing_original_and_ambiguity(tmp_path):
    m=tmp_path/'m.fa';m.write_text('>r\nAACC\n>q\nAANC\n')
    o=tmp_path/'o.fa';o.write_text('>other\nAACC\n')
    q=junction_review(m,'r',1,4,o)['samples'][0]
    assert q['ambiguous_columns']==1 and q['review_status']=='continuity_review'
    assert q['original_window_continuity']=='original_id_missing'


def test_analysis_preserves_effect_tables_with_parent(tmp_path):
    base=Path(__file__).resolve().parents[1]/'examples'
    a,b=tmp_path/'a',tmp_path/'b'
    p=tmp_path/'parent.fa'
    ref=SeqIO.read(base/'reference.gbk','genbank')
    p.write_text('>parent\nCCC'+str(ref.seq)+'GGG\n')
    analyze(base/'MSA.fasta',base/'reference.gbk',a,'TEST_PHAGE.1')
    analyze(base/'MSA.fasta',base/'reference.gbk',b,'TEST_PHAGE.1',parent=p)
    for f in ['variants.tsv','variant_effects.tsv','consequences.tsv','joint_codon_effects.tsv']:
        assert (a/f).read_bytes()==(b/f).read_bytes()
    assert json.loads((b/'boundary_audit.json').read_text())['matches'][0]['parent_start']==4
    assert (b/'boundary_variant_review.tsv').exists()


def test_cli_audit_and_fresh_directory(tmp_path,monkeypatch,capsys):
    from phagevar.cli import main
    gb=tmp_path/'r.gbk';write_ref(gb,'AAGTCC')
    out=tmp_path/'out'
    args=['phagevar','audit','--genbank',str(gb),'--outdir',str(out)]
    monkeypatch.setattr('sys.argv',args)
    assert main()==0
    assert json.loads(capsys.readouterr().out)['reference_changed'] is False
    assert main()==2
    assert 'fresh output' in capsys.readouterr().err


def test_cli_junction_and_bad_interval(tmp_path,monkeypatch,capsys):
    from phagevar.cli import main
    m=tmp_path/'m.fa';m.write_text('>r\nAACC\n>q\nAATC\n')
    args=['phagevar','junction','--msa',str(m),'--reference-id','r','--interval-start','1','--interval-end','4','--outdir',str(tmp_path/'out')]
    monkeypatch.setattr('sys.argv',args)
    assert main()==0
    assert json.loads(capsys.readouterr().out)['samples'][0]['definite_substitutions']==1
    args[args.index('--interval-end')+1]='5'
    assert main()==2
    assert 'interval' in capsys.readouterr().err


def test_parent_fasta_multirecord_and_invalid(tmp_path):
    gb=tmp_path/'r.gbk';write_ref(gb,'AAGTCC')
    p=tmp_path/'p.fa';p.write_text('>a\nAAAAAA\n>b\nGGAAGTCCAA\n')
    r=audit(gb,p,'b')
    assert r['matches'][0]['parent_start']==3
    p.write_text('>a\nA-A\n')
    with pytest.raises(ValueError):audit(gb,p)


def test_junction_insertion_edges_excluded_and_no_continuity(tmp_path):
    m=tmp_path/'m.fa';m.write_text('>r\nA-CC-G\n>q\nATCCTG\n')
    o=tmp_path/'o.fa';o.write_text('>q\nAAAAAA\n')
    r=junction_review(m,'r',2,3,o)['samples'][0]
    assert r['interval_sequence']=='CC' and r['inserted_bases']==0
    assert r['review_status']=='continuity_review'
