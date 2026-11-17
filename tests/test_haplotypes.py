from pathlib import Path
import csv,json
import pytest
from phagevar.haplotypes import reconstruct,audit,summarize
from phagevar.core import analyze


def v(kind,p,ref='',alt='',**kwargs):
    return dict(sample='q',**{'class':kind},reference_position_1based=p,ref=ref,alt=alt,**kwargs)


def test_equivalent_complex_descriptions():
    reference='ACGT'
    a=[v('SNV',2,'C','T')]
    b=[v('deletion',2,'C'),v('insertion',1,alt='T')]
    assert reconstruct(reference,a)==reconstruct(reference,b)=='ATGT'


def test_combined_normalized_events_are_not_assumed():
    assert reconstruct('AAAA',[v('insertion',0,alt='A'),v('deletion',1,'A')])=='AAAA'


@pytest.mark.parametrize('events,target',[
 ([], 'ACGT'),([v('insertion',0,alt='TT')],'TTACGT'),
 ([v('insertion',4,alt='AA')],'ACGTAA'),([v('deletion',1,'ACGT')],''),
 ([v('deletion',2,'CG')],'AT'),([v('SNV',1,'A','T'),v('SNV',4,'T','A')],'TCGA'),
])
def test_endpoints_and_empty_target(events,target):
    assert reconstruct('ACGT',events)==target
    row=audit('ACGT',{'r':'ACGT','q':target},'r',events)[0]
    assert row['status']=='exact_sequence_match'


def test_same_anchor_insertion_order():
    events=[v('insertion',1,alt='G',alignment_start_1based=4),v('insertion',1,alt='T',alignment_start_1based=2)]
    assert reconstruct('AC',events)=='ATGC'
    with pytest.raises(ValueError,match='order'):reconstruct('AC',[v('insertion',1,alt='G'),v('insertion',1,alt='T')])


@pytest.mark.parametrize('events',[
 [v('SNV',1,'A','T'),v('deletion',1,'A')],
 [v('deletion',1,'AC'),v('deletion',2,'CG')],
 [v('deletion',1,'ACG'),v('insertion',1,alt='T')],
 [v('SNV',2,'A','G')],[v('insertion',5,alt='A')],
 [v('insertion',0,alt='N')],[v('deletion',0,'A')],
])
def test_invalid_event_sets(events):
    with pytest.raises(ValueError):reconstruct('ACGT',events)
    assert audit('ACGT',{'r':'ACGT','q':'ACGT'},'r',events)[0]['status']=='invalid_event_set'


def test_missing_calls_detected_and_ambiguity_not_overcalled():
    row=audit('ACGT',{'r':'ACGT','q':'ATGT'},'r',[])[0]
    assert row['status']=='sequence_mismatch' and row['first_differing_query_base_1based']==2
    assert summarize([row])['failed_samples']==['q']
    assert audit('ACGT',{'r':'ACGT','q':'ANGT'},'r',[])[0]['status']=='not_evaluated_ambiguous_input'
    assert audit('ANGT',{'r':'ANGT','q':'ACGT'},'r',[])[0]['status']=='not_evaluated_ambiguous_input'


def test_analyze_writes_reconstruction_audit(tmp_path):
    base=Path(__file__).resolve().parents[1]/'examples'
    analyze(base/'MSA.fasta',base/'reference.gbk',tmp_path/'out','TEST_PHAGE.1')
    q=json.loads((tmp_path/'out/haplotype_summary.json').read_text())
    assert q['sample_status_counts']=={'exact_sequence_match':2}
    assert q['failed_samples']==[]


def test_random_snv_and_indel_composition():
    import random
    random.seed(812)
    for _ in range(100):
        ref=''.join(random.choice('ACGT') for i in range(30))
        # Deliberately separated sites permit a distinct simple slice oracle.
        p=random.randrange(2,8);d=random.randrange(12,18);anchor=random.randrange(22,30)
        alt=next(x for x in 'ACGT' if x!=ref[p]);ins=random.choice('ACGT')*random.randrange(1,4)
        expected=ref[:p]+alt+ref[p+1:d]+ref[d+2:anchor]+ins+ref[anchor:]
        events=[v('SNV',p+1,ref[p],alt),v('deletion',d+1,ref[d:d+2]),v('insertion',anchor,alt=ins)]
        random.shuffle(events)
        assert reconstruct(ref,events)==expected


def test_cli_existing_event_audit(tmp_path,monkeypatch,capsys):
    from phagevar.cli import main
    m=tmp_path/'m.fa';m.write_text('>r\nACGT\n>q\nATGT\n')
    vfile=tmp_path/'v.tsv';vfile.write_text('sample\tvariant_id\tclass\treference_position_1based\tref\talt\nq\tx\tSNV\t2\tC\tT\n')
    monkeypatch.setattr('sys.argv',['phagevar','haplotypes','--msa',str(m),'--reference-id','r','--variants',str(vfile),'--outdir',str(tmp_path/'o')])
    assert main()==0
    assert json.loads(capsys.readouterr().out)['sample_status_counts']=={'exact_sequence_match':1}
    assert main()==2
