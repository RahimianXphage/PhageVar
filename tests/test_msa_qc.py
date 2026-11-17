import random,json
from pathlib import Path
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
import pytest
from phagevar.msa_qc import compare,assess
from phagevar.core import analyze


def genome(n=3000):
 rng=random.Random(725);return ''.join(rng.choice('ACGT') for _ in range(n))


def test_good_forward_not_blocked():
 s=genome();r=compare(s,s)
 assert not r['blocking_flags'];assert r['dominant_orientation']=='forward';assert not r['possible_start_shift']
 assert r['forward_seed_start_MSA_colocation_fraction']==1


def test_reverse_and_shift_identified():
 s=genome();rot=s[800:]+s[:800];bad=str(Seq(rot).reverse_complement())
 r=compare(s,bad)
 assert 'suspect_reverse_orientation' in r['blocking_flags']
 assert r['possible_start_shift']


def test_forward_shift_misplacement_blocked():
 s=genome();r=compare(s,s[800:]+s[:800])
 assert r['dominant_orientation']=='forward' and r['possible_start_shift']
 assert 'MSA_anchor_misplacement' in r['blocking_flags']


def test_repetitive_inconclusive_not_certified():
 r=compare('ATGC'*750,'GCAT'*750)
 assert r['dominant_orientation']=='inconclusive'
 assert 'insufficient_unique_seed_evidence' in r['flags']


def test_short_input_inconclusive():
 r=compare('ATGAAATAA','ATGAAGTAA')
 assert r['dominant_orientation']=='inconclusive' and not r['blocking_flags']


def test_true_correctly_aligned_insertion_not_blocked():
 s=genome();ref=s[:1000]+'---'+s[1000:];alt=s[:1000]+'ACG'+s[1000:]
 r=compare(ref,alt);assert not r['blocking_flags'];assert r['forward_seed_start_MSA_colocation_fraction']>.95


def test_low_similarity_is_not_orientation_diagnosis():
 s=genome();rng=random.Random(52);other=''.join(rng.choice('ACGT') for _ in s)
 r=compare(s,other);assert 'low_current_MSA_identity' in r['flags']
 assert not r['blocking_flags'];assert r['dominant_orientation']=='inconclusive'


def test_stop_before_variant_outputs_and_override(tmp_path):
 from Bio.SeqFeature import SeqFeature,SimpleLocation
 s=genome(3000);ref=SeqRecord(Seq(s),id='ref',annotations={'molecule_type':'DNA'})
 # Sequence-only GenBank tests preflight without requiring gene interpretation.
 gb=tmp_path/'ref.gbk';SeqIO.write(ref,gb,'genbank')
 msa=tmp_path/'msa.fa';msa.write_text('>ref\n'+s+'\n>other\n'+str(Seq(s).reverse_complement())+'\n')
 before=msa.read_bytes()
 with pytest.raises(ValueError,match='preflight'):
  analyze(msa,gb,tmp_path/'blocked','ref')
 assert (tmp_path/'blocked/msa_qc.json').exists()
 assert not (tmp_path/'blocked/variants.tsv').exists()
 qc=json.loads((tmp_path/'blocked/msa_qc.json').read_text());assert not qc['analysis_allowed']
 result=analyze(msa,gb,tmp_path/'override','ref',allow_suspect_msa=True)
 assert result['msa_qc_status']=='blocked' and result['msa_qc_override']
 assert msa.read_bytes()==before


def test_ambiguity_recorded_and_not_used_as_exact_seed():
 s=genome();alt=s[:100]+'N'+s[101:]
 report=assess([SeqRecord(Seq(s),id='ref'),SeqRecord(Seq(alt),id='sample')],'ref')
 assert report['sequence_inventory'][1]['ambiguous_bases']==1
 assert report['status']=='review_required'


def test_qc_validates_ids_and_lengths():
 with pytest.raises(ValueError,match='unique'):
  assess([SeqRecord(Seq('ACGT'),id='same'),SeqRecord(Seq('ACGT'),id='same')],'same')
 with pytest.raises(ValueError,match='equally aligned'):
  assess([SeqRecord(Seq('ACGT'),id='a'),SeqRecord(Seq('ACG'),id='b')],'a')
