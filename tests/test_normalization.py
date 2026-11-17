import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,FeatureLocation,CompoundLocation
from phagevar.normalization import normalize_event,edit,normalize_variants,read_variants


def v(kind,p,ref='',alt='',i='x'):
    return {'sample':'s','variant_id':i,'class':kind,'reference_position_1based':p,'ref':ref,'alt':alt}


@pytest.mark.parametrize('s,event,expected',[
 ('CAAAG',v('deletion',4,'A'),(2,'A','')),
 ('CATATG',v('deletion',4,'AT'),(2,'AT','')),
 ('CATATG',v('insertion',5,alt='AT'),(1,'','AT')),
 ('AAAA',v('insertion',4,alt='A'),(0,'','A')),
 ('ACGT',v('deletion',1,'AC'),(1,'AC','')),
 ('ACGT',v('SNV',2,'C','T'),(2,'C','T')),
])
def test_normalization_examples(s,event,expected):
    r=normalize_event(s,event)
    assert (r['normalized_position'],r['normalized_ref'],r['normalized_alt'])==expected
    assert r['single_event_equivalence_verified']
    # Normalizing again must be idempotent.
    again=normalize_event(s,v(event['class'],*expected))
    assert again['left_shift_bp']==0


def test_anchoring_at_both_ends_and_entire_deletion():
    for event,expected in [(v('insertion',0,alt='T'),(1,'A','TA')),
       (v('insertion',4,alt='T'),(3,'G','GT')),
       (v('deletion',1,'A'),(1,'AC','C')),
       (v('deletion',4,'T'),(3,'GT','G'))]:
        r=normalize_event('ACGT',event)
        assert (r['vcf_position'],r['vcf_ref'],r['vcf_alt'])==expected
    r=normalize_event('ACGT',v('deletion',1,'ACGT'))
    assert r['vcf_status']=='whole_reference_deletion_not_representable'
    assert r['vcf_ref']==''


def test_randomized_leftmost_by_bruteforce():
    import random
    random.seed(82)
    for _ in range(200):
        s=''.join(random.choice('ACGT') for _ in range(random.randint(3,30)))
        kind=random.choice(['insertion','deletion'])
        if kind=='deletion':
            start=random.randrange(len(s));deleted=s[start:start+random.randint(1,4)];inserted='';p=start+1
        else:
            start=random.randrange(len(s)+1);deleted='';inserted=''.join(random.choice('ACGT') for _ in range(random.randint(1,4)));p=start
        r=normalize_event(s,v(kind,p,deleted,inserted))
        hap=edit(s,kind,p,deleted,inserted)
        possibilities=[]
        for j in range(len(s)+1):
            if kind=='deletion':
                if j+len(deleted)<=len(s) and s[:j]+s[j+len(deleted):]==hap:possibilities.append(j+1)
            else:
                ins=hap[j:j+len(inserted)]
                if s[:j]+ins+s[j:]==hap:possibilities.append(j)
        assert r['normalized_position']==min(possibilities)


@pytest.mark.parametrize('event',[
 v('deletion',2,'A'),v('insertion',5,alt='A'),v('deletion',0,'A'),
 v('SNV',1,'A','A'),v('SNV',1,'AC','GT'),v('complex',1,'A','TT'),
 v('insertion',1,'A','T'),v('insertion',1),v('deletion',1),v('insertion',1,alt='N')])
def test_invalid_alleles_rejected(event):
    with pytest.raises(ValueError):normalize_event('ACGT',event)


def test_ambiguity_blocks_shifting():
    r=normalize_event('NAAA',v('deletion',4,'A'))
    assert r['normalized_position']==2


def test_boundary_flags_on_overlapping_reverse_and_compound_cds():
    r=SeqRecord(Seq('CAAAAAG'),id='r')
    r.features=[SeqFeature(FeatureLocation(3,6,strand=-1),type='CDS',qualifiers={'locus_tag':['reverse']}),
       SeqFeature(CompoundLocation([FeatureLocation(0,2),FeatureLocation(5,7)]),type='CDS',qualifiers={'locus_tag':['split']})]
    rows,summary=normalize_variants(r,[v('deletion',5,'A')],1)
    assert rows[0]['original_CDS_ids']=='reverse'
    assert rows[0]['normalized_CDS_ids']=='split'
    assert rows[0]['review_status']=='CDS_boundary_representation_review'
    assert summary['CDS_overlap_set_changed']==1


def test_original_end_flag_preserved_when_normalization_moves_away():
    r=SeqRecord(Seq('CAAAAAAA'),id='r')
    row=normalize_variants(r,[v('deletion',8,'A')],1)[0][0]
    assert row['original_reference_end_review']
    assert not row['normalized_reference_end_review']
    assert row['review_status']=='reference_end_review'


def test_empty_and_duplicate_events_and_header(tmp_path):
    r=SeqRecord(Seq('ACGT'),id='r')
    assert normalize_variants(r,[])[1]['events']==0
    with pytest.raises(ValueError):normalize_variants(r,[v('deletion',1,'A'),v('deletion',1,'A')])
    p=tmp_path/'bad.tsv';p.write_text('sample\n')
    with pytest.raises(ValueError):read_variants(p)


def test_cli_normalize(tmp_path,monkeypatch,capsys):
    from Bio import SeqIO
    from phagevar.cli import main
    r=SeqRecord(Seq('CAAAG'),id='r',annotations={'molecule_type':'DNA'})
    gb=tmp_path/'r.gbk';SeqIO.write([r],gb,'genbank')
    p=tmp_path/'v.tsv';p.write_text('sample\tvariant_id\tclass\treference_position_1based\tref\talt\ns\tx\tdeletion\t4\tA\t\n')
    monkeypatch.setattr('sys.argv',['phagevar','normalize','--genbank',str(gb),'--variants',str(p),'--outdir',str(tmp_path/'out')])
    assert main()==0
    assert 'left_shifted_indels' in capsys.readouterr().out
    assert (tmp_path/'out/normalized_variants.tsv').exists()
    assert main()==2
