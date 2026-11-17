import csv
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, SimpleLocation, CompoundLocation, BeforePosition
from phagevar.core import analyze


def run(tmp_path,ref,alt,features=None,strand=1):
    original=ref.replace('-','')
    r=SeqRecord(Seq(original),id='ref',annotations={'molecule_type':'DNA'})
    r.features=features or [SeqFeature(SimpleLocation(0,len(original),strand=strand),type='CDS',qualifiers={'locus_tag':['gene'],'transl_table':['11']})]
    SeqIO.write(r,tmp_path/'r.gbk','genbank');(tmp_path/'a.fa').write_text('>ref\n'+ref+'\n>sample\n'+alt+'\n')
    out=tmp_path/'out';analyze(tmp_path/'a.fa',tmp_path/'r.gbk',out,'ref')
    read=lambda name:list(csv.DictReader((out/name).open(),delimiter='\t'))
    return read('variant_effects.tsv'),read('consequences.tsv'),read('joint_codon_effects.tsv')


@pytest.mark.parametrize('alt,term',[
 ('ACGAAAGAATAA','start_lost'),('ATGAAGGAATAA','synonymous_variant'),
 ('ATGAAAGCATAA','missense_variant'),('ATGAAATAATAA','stop_gained'),
 ('ATGAAAGAACAA','stop_lost'),('ATGAAAGAATAG','stop_retained_variant')])
def test_codon_terms(tmp_path,alt,term):
    effects,_,_=run(tmp_path,'ATGAAAGAATAA',alt)
    assert term in {x['term'] for x in effects}


@pytest.mark.parametrize('ref,alt,expected,delta',[
 ('ATG---AAAGAATAA','ATGCCCAAAGAATAA','inframe_insertion',3),
 ('ATG-AAAGAATAA','ATGTAAAGAATAA','frameshift_variant',1),
 ('ATGAAAGAATAA','ATG---GAATAA','inframe_deletion',-3),
 ('ATGAAAGAATAA','ATG-AAGAATAA','frameshift_variant',-1)])
def test_indels(tmp_path,ref,alt,expected,delta):
    effects,summaries,_=run(tmp_path,ref,alt)
    e,=effects;assert expected in e['term'];assert int(e['coding_length_change'])==delta
    assert summaries[0]['interpretation_status']=='evaluated'


def test_reverse_indel(tmp_path):
    ref=str(Seq('ATG---AAAGAATAA').reverse_complement());alt=str(Seq('ATGCCCAAAGAATAA').reverse_complement())
    e,s,_=run(tmp_path,ref,alt,strand=-1)
    assert e[0]['term']=='inframe_insertion';assert s[0]['protein_alt']=='MPKE*'


def test_joint_codon_not_sum_independent(tmp_path):
    e,s,j=run(tmp_path,'ATGAAAGAATAA','ATGGGAGAATAA')
    assert [x['amino_acid_alt'] for x in e]==['E','R']
    assert j[0]['codon_alt']=='GGA';assert j[0]['amino_acid_alt']=='G'
    assert len(j[0]['variant_ids'].split(','))==2


def test_overlapping_genes_all_get_effect(tmp_path):
    features=[SeqFeature(SimpleLocation(0,12,strand=1),type='CDS',qualifiers={'locus_tag':['a']}),SeqFeature(SimpleLocation(3,9,strand=1),type='CDS',qualifiers={'locus_tag':['b']})]
    e,_,_=run(tmp_path,'ATGAAAGAATAA','ATGAGAGAATAA',features)
    assert {x['feature_id'] for x in e}=={'a','b'}


def test_frame_restoration_still_reports_intermediate_frameshift(tmp_path):
    e,s,_=run(tmp_path,'ATG-AAAGAATAA','ATGCAA-GAATAA')
    assert len(e)==2
    assert s[0]['net_frame_offset']=='0'
    assert s[0]['frameshifting_event_count']=='2'
    assert 'frameshift_with_net_frame_restored' in s[0]['term']


def test_join_gap_outside_not_coding(tmp_path):
    features=[SeqFeature(CompoundLocation([SimpleLocation(0,3,strand=1),SimpleLocation(6,9,strand=1)]),type='CDS',qualifiers={'locus_tag':['joined']})]
    e,s,_=run(tmp_path,'ATGCCCTAA','ATG---TAA',features)
    assert e[0]['term']=='outside_CDS';assert not s


def test_boundary_insertion_is_unresolved(tmp_path):
    features=[SeqFeature(SimpleLocation(3,12,strand=1),type='CDS',qualifiers={'locus_tag':['inside']})]
    e,s,_=run(tmp_path,'CCC-ATGAAATAA','CCCTATGAAATAA',features)
    assert e[0]['interpretation_status']=='boundary_insertion'
    assert s[0]['interpretation_status']=='boundary_insertion'


def test_partial_CDS_deferred(tmp_path):
    features=[SeqFeature(SimpleLocation(BeforePosition(0),12,strand=1),type='CDS')]
    e,s,_=run(tmp_path,'ATGAAAGAATAA','ATGAGAGAATAA',features)
    assert e[0]['interpretation_status']=='partial_CDS_not_supported'


def test_ambiguous_codon_not_joint_called(tmp_path):
    e,s,j=run(tmp_path,'ATGAAAGAATAA','ATGARGGAATAA')
    assert s[0]['interpretation_status']=='unsupported';assert not j


def test_complete_deletion(tmp_path):
    e,s,_=run(tmp_path,'ATGAAAGAATAA','------------')
    assert 'feature_ablation' in e[0]['term'];assert s[0]['protein_alt']==''


def test_joint_changes_remove_independent_stop_gain(tmp_path):
    e,s,j=run(tmp_path,'ATGAAAGAATAA','ATGAAATGGTAA')
    assert any(x['term']=='stop_gained' for x in e)
    assert j[0]['codon_alt']=='TGG' and j[0]['amino_acid_alt']=='W'
    assert 'stop_gained' not in s[0]['term']


def test_reverse_joined_cds_reconstruction(tmp_path):
    features=[SeqFeature(CompoundLocation([SimpleLocation(7,13,strand=-1),SimpleLocation(0,3,strand=-1)]),type='CDS',qualifiers={'locus_tag':['reverse_join']})]
    e,s,j=run(tmp_path,'TTACCCCTTTCAT','TTACCCCTTCCAT',features)
    assert e[0]['term']=='missense_variant'
    assert s[0]['protein_ref']=='MK*' and s[0]['protein_alt']=='ME*'


def test_explicit_table4_consequence(tmp_path):
    f=[SeqFeature(SimpleLocation(0,9,strand=1),type='CDS',qualifiers={'transl_table':['4']})]
    e,s,_=run(tmp_path,'ATGTGATAA','ATGTGGTAA',f)
    assert e[0]['term']=='synonymous_variant'
    assert s[0]['protein_ref']=='MW*'


def test_invalid_supplied_protein_prevents_confident_effect(tmp_path):
    f=[SeqFeature(SimpleLocation(0,12,strand=1),type='CDS',qualifiers={'translation':['WRONG']})]
    e,s,_=run(tmp_path,'ATGAAAGAATAA','ATGAGAGAATAA',f)
    assert e[0]['term']=='unresolved'
    assert e[0]['interpretation_status']=='reference_mismatch_requires_review'


def test_opposite_strand_overlaps_get_separate_codon_changes(tmp_path):
    f=[SeqFeature(SimpleLocation(0,12,strand=1),type='CDS',qualifiers={'locus_tag':['plus']}),SeqFeature(SimpleLocation(0,12,strand=-1),type='CDS',qualifiers={'locus_tag':['minus']})]
    e,_,_=run(tmp_path,'ATGAAAGAATAA','ATGAGAGAATAA',f)
    assert {x['feature_id'] for x in e}=={'plus','minus'}
    plus=next(x for x in e if x['feature_id']=='plus');minus=next(x for x in e if x['feature_id']=='minus')
    assert plus['codon_ref']=='AAA' and plus['codon_alt']=='AGA'
    assert minus['codon_ref']=='TTT' and minus['codon_alt']=='TCT'


def test_inframe_insertion_introducing_stop(tmp_path):
    e,s,_=run(tmp_path,'ATG---AAAGAATAA','ATGTAAAAAGAATAA')
    assert 'inframe_insertion' in e[0]['term'] and 'stop_gained' in e[0]['term']
    assert 'stop_gained' in s[0]['term']


def test_deleted_start_not_rescued_by_downstream_atg(tmp_path):
    e,s,_=run(tmp_path,'ATGATGAAATAA','---ATGAAATAA')
    assert 'start_lost' in e[0]['term']
    assert 'start_lost' in s[0]['term']
