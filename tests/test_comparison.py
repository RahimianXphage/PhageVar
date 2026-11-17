import csv,json,hashlib
from pathlib import Path
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,FeatureLocation
from phagevar.core import analyze
from phagevar.comparison import compare_runs


def build(tmp_path,ref='CAAAG',a='C-AAG',b='CAA-G'):
    b=b.replace(' ','')
    gb=tmp_path/'r.gbk';r=SeqRecord(Seq(ref),id='r',annotations={'molecule_type':'DNA'})
    SeqIO.write(r,gb,'genbank')
    paths=[]
    for label,query in [('a',a),('b',b)]:
        msa=tmp_path/f'{label}.fa';msa.write_text(f'>r\n{ref}\n>q\n{query}\n')
        out=tmp_path/label;analyze(msa,gb,out,'r');paths.extend([out,msa])
    return paths[0],paths[2],paths[1],paths[3]


def test_equivalent_deletion_placements(tmp_path):
    a,b,ma,mb=build(tmp_path,a='C-AAG',b='CAA-G')
    r=compare_runs(a,b,ma,mb,tmp_path/'compare')
    assert r['identical_ungapped_input_sequences_verified']
    assert r['matched_event_multiplicity']==1
    assert r['normalized_allele_key_status_counts']=={'same_normalized_allele_count':1}
    assert not r['samples_with_allele_or_CDS_summary_disagreement']


def test_identical_run_not_independent_validation(tmp_path):
    a,b,ma,mb=build(tmp_path,a='C-AAG',b='CAA-G')
    r=compare_runs(a,a,ma,ma,tmp_path/'o')
    assert r['same_MSA_file']
    assert 'not biological validation' in r['interpretation']
    with pytest.raises(ValueError,match='fresh'):compare_runs(a,a,ma,ma,tmp_path/'o')


def test_input_sequence_mismatch_rejected(tmp_path):
    a,b,ma,mb=build(tmp_path,a='C-AAG',b='CTA-G')
    with pytest.raises(ValueError,match='identical IDs'):compare_runs(a,b,ma,mb,tmp_path/'o')


def test_wrong_msa_and_annotation_hash_rejected(tmp_path):
    a,b,ma,mb=build(tmp_path,a='C-AAG',b='CAA-G')
    with pytest.raises(ValueError,match='MSA hash'):compare_runs(a,b,mb,mb,tmp_path/'o')
    p=b/'run_manifest.json';m=json.loads(p.read_text());m['inputs']['genbank']['sha256']='different';p.write_text(json.dumps(m))
    with pytest.raises(ValueError,match='GenBank'):compare_runs(a,b,ma,mb,tmp_path/'o')


def test_absent_cds_and_boundary_disagreement(tmp_path):
    # Same deletion sequence; one placement removes a gene base, the other does not.
    gb=tmp_path/'r.gbk';r=SeqRecord(Seq('AAAAAATAA'),id='r',annotations={'molecule_type':'DNA'})
    f=SeqFeature(FeatureLocation(3,9),type='CDS',qualifiers={'locus_tag':['x'],'transl_table':['11']})
    r.features=[f];SeqIO.write(r,gb,'genbank')
    paths=[]
    for label,q in [('a','-AAAAATAA'),('b','AAAAA-TAA')]:
        m=tmp_path/f'{label}.fa';m.write_text(f'>r\n{r.seq}\n>q\n{q}\n');out=tmp_path/label;analyze(m,gb,out,'r');paths.append((out,m))
    summary=compare_runs(paths[0][0],paths[1][0],paths[0][1],paths[1][1],tmp_path/'o')
    assert summary['normalized_allele_key_status_counts']=={'same_normalized_allele_count':1}
    assert summary['combined_CDS_status_counts']=={'CDS_summary_presence_disagreement':1}
    assert summary['samples_with_allele_or_CDS_summary_disagreement']==['q']


def test_raw_normalized_mixing_rejected(tmp_path):
    a,b,ma,mb=build(tmp_path,a='C-AAG',b='CAA-G')
    p=b/'normalized_variants.tsv';p.write_text(p.read_text().replace('PV00000001','PV00000099'))
    with pytest.raises(ValueError,match='event IDs'):compare_runs(a,b,ma,mb,tmp_path/'o')


def test_cli_comparison(tmp_path,monkeypatch,capsys):
    from phagevar.cli import main
    a,b,ma,mb=build(tmp_path,a='C-AAG',b='CAA-G')
    monkeypatch.setattr('sys.argv',['phagevar','compare','--left',str(a),'--right',str(b),'--left-msa',str(ma),'--right-msa',str(mb),'--outdir',str(tmp_path/'o')])
    assert main()==0
    assert json.loads(capsys.readouterr().out)['matched_event_multiplicity']==1


def test_unresolved_boundary_is_not_cleared_by_agreement(tmp_path):
    gb=tmp_path/'r.gbk';r=SeqRecord(Seq('ATGAAATAA'),id='r',annotations={'molecule_type':'DNA'})
    r.features=[SeqFeature(FeatureLocation(3,9),type='CDS',qualifiers={'locus_tag':['x'],'transl_table':['11']})]
    SeqIO.write(r,gb,'genbank')
    m=tmp_path/'m.fa';m.write_text('>r\nATG-AAATAA\n>q\nATGTAAATAA\n')
    analyze(m,gb,tmp_path/'a','r')
    result=compare_runs(tmp_path/'a',tmp_path/'a',m,m,tmp_path/'o')
    assert result['combined_CDS_status_counts']=={'unresolved_in_one_or_both_runs':1}
    with (tmp_path/'o/allele_comparison.tsv').open() as f:row=next(csv.DictReader(f,delimiter='\t'))
    assert row['left_source_review_statuses']=='reference_end_review'


def test_unchanged_controls_without_calls(tmp_path):
    a,b,ma,mb=build(tmp_path,a='CAAAG',b='CAAAG')
    result=compare_runs(a,b,ma,mb,tmp_path/'o')
    assert result['left_events']==result['right_events']==0
    assert result['combined_CDS_status_counts']=={}


def test_equivalent_complex_decomposition_is_explicit(tmp_path):
    gb=tmp_path/'r.gbk';SeqIO.write(SeqRecord(Seq('ACGT'),id='r',annotations={'molecule_type':'DNA'}),gb,'genbank')
    paths=[]
    for label,text in [('a','>r\nACGT\n>q\nATGT\n'),('b','>r\nA-CGT\n>q\nAT-GT\n')]:
        msa=tmp_path/f'{label}.fa';msa.write_text(text);out=tmp_path/label;analyze(msa,gb,out,'r');paths.append((out,msa))
    q=compare_runs(paths[0][0],paths[1][0],paths[0][1],paths[1][1],tmp_path/'o')
    assert q['haplotype_comparison_status_counts']=={'equivalent_sequence_different_event_decomposition':1}


def test_inconsistent_callset_cannot_pass_sequence_audit(tmp_path):
    a,b,ma,mb=build(tmp_path)
    p=b/'variants.tsv'
    rows=list(csv.DictReader(p.open(),delimiter='\t'))
    rows[0]['ref']='C' # mismatches the deletion's reference base
    with p.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
    q=compare_runs(a,b,ma,mb,tmp_path/'o')
    assert q['haplotype_comparison_status_counts']=={'callset_sequence_inconsistency':1}
