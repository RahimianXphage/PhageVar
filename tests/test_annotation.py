from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation, CompoundLocation, BeforePosition
from phagevar.annotation import audit_cds, gap_overlaps


def test_alternative_start():
    r=SeqRecord(Seq('GTGAAATAA'))
    f=SeqFeature(FeatureLocation(0,9,strand=1),type='CDS',qualifiers={'translation':['MK'],'transl_table':['11']})
    assert audit_cds(r,f)['validation_status']=='match'


def test_reverse_frame():
    r=SeqRecord(Seq('TTATTTCAC'))
    f=SeqFeature(FeatureLocation(0,9,strand=-1),type='CDS',qualifiers={'translation':['MK']})
    assert audit_cds(r,f)['validation_status']=='match'


def test_overlapping_independent_frames():
    r=SeqRecord(Seq('ATGAAATAA'))
    a=SeqFeature(FeatureLocation(0,9,strand=1),type='CDS',qualifiers={'translation':['MK']})
    b=SeqFeature(FeatureLocation(1,7,strand=1),type='CDS',qualifiers={'translation':['*N']})
    assert audit_cds(r,a)['validation_status']=='match'
    assert audit_cds(r,b)['validation_status']=='match'
    assert audit_cds(r,b)['start_status']=='unrecognized_start'


def test_join_excluded_gap():
    f=SeqFeature(CompoundLocation([FeatureLocation(0,3,strand=1),FeatureLocation(6,9,strand=1)]),type='CDS')
    assert not gap_overlaps(f,list(range(1,10)),'ATGCCCTAA','ATG---TAA')
    assert gap_overlaps(f,list(range(1,10)),'ATGCCCTAA','A-GCCCTAA')


def test_insertion_inside_part_and_boundary():
    f=SeqFeature(FeatureLocation(0,3,strand=1),type='CDS')
    assert gap_overlaps(f,[1,None,2,3],'A-TG','ACTG')
    assert not gap_overlaps(f,[1,2,3,None],'ATG-','ATGC')


def test_offset_and_partial():
    r=SeqRecord(Seq('AATGAAATAA'))
    f=SeqFeature(FeatureLocation(BeforePosition(0),10,strand=1),type='CDS',qualifiers={'codon_start':['2'],'translation':['MK']})
    result=audit_cds(r,f)
    assert result['validation_status']=='match'
    assert result['start_status']=='partial_or_offset'


def test_exception_is_not_guessed():
    r=SeqRecord(Seq('ATGTGATAA'))
    f=SeqFeature(FeatureLocation(0,9,strand=1),type='CDS',qualifiers={'transl_except':['(pos:4..6,aa:Sec)']})
    assert audit_cds(r,f)['validation_status']=='exception_requires_review'


def test_explicit_alternative_table():
    r=SeqRecord(Seq('ATGTGATAA'))
    f=SeqFeature(FeatureLocation(0,9,strand=1),type='CDS',qualifiers={'transl_table':['4'],'translation':['MW']})
    assert audit_cds(r,f)['validation_status']=='match'


def test_pharokka_phanotate_literal_alternative_start():
    r=SeqRecord(Seq('GTGAAATAA'))
    f=SeqFeature(FeatureLocation(0,9,strand=1),type='CDS',qualifiers={'translation':['VK'],'transl_table':['11']})
    result=audit_cds(r,f)
    assert result['validation_status']=='match'
    assert result['protein_convention']=='literal_codons'


def test_internal_stop_not_hidden_by_to_stop():
    r=SeqRecord(Seq('ATGTAAAAATAA'))
    f=SeqFeature(FeatureLocation(0,12,strand=1),type='CDS',qualifiers={'translation':['M']})
    assert audit_cds(r,f)['validation_status']=='mismatch_requires_review'
