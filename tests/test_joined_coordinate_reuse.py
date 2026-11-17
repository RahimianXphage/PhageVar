from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,FeatureLocation,CompoundLocation
import pytest,csv
from phagevar.annotation import audit_cds
from phagevar.core import analyze
from phagevar.effects import reconstruct


def test_reused_coordinate_translation_valid_but_effect_unresolved(tmp_path):
 r=SeqRecord(Seq('ATGAATAA'),id='r',annotations={'molecule_type':'DNA'})
 r.features=[SeqFeature(CompoundLocation([FeatureLocation(0,4,strand=1),FeatureLocation(3,8,strand=1)]),type='CDS',qualifiers={'locus_tag':['reuse'],'translation':['MK'],'transl_table':['11']})]
 audit=audit_cds(r,r.features[0]);assert audit['validation_status']=='match'
 assert 'reuses reference' in audit['warning']
 gb=tmp_path/'r.gbk';SeqIO.write(r,gb,'genbank')
 m=tmp_path/'m.fa';m.write_text('>r\nATGAATAA\n>q\nATGGATAA\n')
 analyze(m,gb,tmp_path/'out','r')
 with (tmp_path/'out/variant_effects.tsv').open() as f:row=next(csv.DictReader(f,delimiter='\t'))
 assert row['interpretation_status']=='reused_reference_positions_require_review'
 assert row['term']=='unresolved' and row['codon_ref']=='' and row['cds_position_1based']==''


def test_disjoint_join_still_evaluated(tmp_path):
 r=SeqRecord(Seq('ATGCCCAAATAA'),id='r',annotations={'molecule_type':'DNA'})
 r.features=[SeqFeature(CompoundLocation([FeatureLocation(0,3,strand=1),FeatureLocation(6,12,strand=1)]),type='CDS',qualifiers={'locus_tag':['join'],'translation':['MK'],'transl_table':['11']})]
 gb=tmp_path/'r.gbk';SeqIO.write(r,gb,'genbank')
 m=tmp_path/'m.fa';m.write_text('>r\nATGCCCAAATAA\n>q\nATGCCCGAATAA\n')
 analyze(m,gb,tmp_path/'out','r')
 with (tmp_path/'out/variant_effects.tsv').open() as f:row=next(csv.DictReader(f,delimiter='\t'))
 assert row['interpretation_status']=='evaluated' and row['term']=='missense_variant'


@pytest.mark.parametrize('strand',[1,-1])
def test_reconstruction_cache_preserves_sequence(strand):
 m={'feature':SeqFeature(FeatureLocation(0,12,strand=strand),type='CDS')}
 ref='ATG--CCCAAATAA';sample='ATGTTCCCAAATAA';coord=[];p=0
 for c in ref:
  if c!='-':p+=1;coord.append(p)
  else:coord.append(None)
 col={p-1:k for k,p in enumerate(coord) if p is not None}
 a=reconstruct(m,coord,ref,sample);b=reconstruct(m,coord,ref,sample,col)
 expected=sample if strand==1 else str(Seq(sample).reverse_complement())
 assert a==b==expected


def test_iupac_reference_retained_without_guessing(tmp_path):
 r=SeqRecord(Seq('ATGAAATAAM'),id='r',annotations={'molecule_type':'DNA'})
 r.features=[SeqFeature(FeatureLocation(0,9,strand=1),type='CDS',qualifiers={'locus_tag':['x'],'translation':['MK'],'transl_table':['11']})]
 gb=tmp_path/'r.gbk';SeqIO.write(r,gb,'genbank')
 m=tmp_path/'m.fa';m.write_text('>r\nATGAAATAAM\n>q\nATGAGATAAM\n')
 report=analyze(m,gb,tmp_path/'o','r')
 assert report['variant_classes']=={'SNV':1}
 import json
 summary=json.loads((tmp_path/'o/haplotype_summary.json').read_text())
 assert summary['sample_status_counts']=={'not_evaluated_ambiguous_input':1}
 assert str(SeqIO.read(gb,'genbank').seq).endswith('M')


def test_iupac_normalization_anchor_is_explicitly_unrepresentable():
 from phagevar.normalization import normalize_event
 r=normalize_event('RAAA',{'class':'deletion','reference_position_1based':4,'ref':'A','alt':''})
 assert r['normalized_position']==2 and r['single_event_equivalence_verified']
 assert r['vcf_status']=='ambiguous_anchor_not_representable' and r['vcf_ref']==''
