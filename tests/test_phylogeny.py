from io import StringIO
from itertools import product,combinations
from pathlib import Path
import json
import pytest
from Bio import Phylo,SeqIO
from phagevar.phylogeny import load_tree,minimum_steps,edge_splits
from phagevar.core import analyze


def treefile(tmp_path,text):
 p=tmp_path/'tree.nhx';p.write_text(text);return p


def test_unrooted_default(tmp_path):
 p=treefile(tmp_path,'(A:1,B:2,(C:1,D:1):1);')
 t,m=load_tree(p,['A','B','C','D'])
 assert not t.rooted and m['rooting_mode']=='unrooted'
 assert edge_splits(t)==[(('A','B'),('C','D'))]


def test_midpoint_distances_preserved(tmp_path):
 p=treefile(tmp_path,'(A:10,B:1,(C:1,D:1):1);')
 t0,_=load_tree(p,['A','B','C','D']);t,m=load_tree(p,['A','B','C','D'],rooting='midpoint')
 assert t.rooted and m['rooting_mode']=='midpoint'
 for a,b in combinations(['A','B','C','D'],2):assert t.distance(a,b)==pytest.approx(t0.distance(a,b))
 assert edge_splits(t)==edge_splits(t0)


def test_as_provided_explicit_declaration(tmp_path):
 p=treefile(tmp_path,'((A,B),(C,D));');t,m=load_tree(p,['A','B','C','D'],rooting='as-provided')
 assert t.rooted and not m['parser_rooted_flag']


def test_nexus_translation_block(tmp_path):
 p=treefile(tmp_path,'#NEXUS\nBegin trees;\nTranslate 1 A, 2 B, 3 C, 4 D;\nTree t = [&U] (1,2,(3,4));\nEnd;\n')
 t,m=load_tree(p,['A','B','C','D']);assert m['format']=='nexus'
 assert {x.name for x in t.get_terminals()}=={'A','B','C','D'}


@pytest.mark.parametrize('text,ids,rooting,match',[
 ('(A,B);',['A','C'],'unrooted','IDs differ'),
 ('(A,A);',['A','B'],'unrooted','unique'),
 ('(A,B);',['A','B'],'midpoint','every edge'),
 ('(A:0,B:0);',['A','B'],'midpoint','positive'),
 ('(A:-1,B:1);',['A','B'],'unrooted','nonnegative'),
 ('(A,B);\n(A,B);',['A','B'],'unrooted','exactly one')])
def test_invalid_inputs(tmp_path,text,ids,rooting,match):
 with pytest.raises(ValueError,match=match):load_tree(treefile(tmp_path,text),ids,rooting=rooting)


def test_polytomy_not_arbitrary_binary_resolution():
 t=Phylo.read(StringIO('(A,B,C,D);'),'newick')
 assert minimum_steps(t,dict(A='A',B='A',C='G',D='G'))==2


def test_sankoff_matches_exhaustive_internal_assignments():
 t=Phylo.read(StringIO('(A,B,(C,D));'),'newick');nodes=list(t.get_nonterminals());tips=['A','B','C','D']
 for bases in product('ACGT',repeat=4):
  states=dict(zip(tips,bases));best=10**9
  for assignment in product('ACGT',repeat=len(nodes)):
   labels=dict(zip(nodes,assignment))
   labels.update({c:states[c.name] for c in t.get_terminals()})
   score=sum(labels[p]!=labels[ch] for p in nodes for ch in p.clades)
   best=min(best,score)
  assert minimum_steps(t,states)==best


def test_score_rerooting_invariant(tmp_path):
 p=treefile(tmp_path,'(A:10,B:1,(C:1,D:1):1);');t,_=load_tree(p,['A','B','C','D']);r,_=load_tree(p,['A','B','C','D'],rooting='midpoint')
 for states in product('ACGT',repeat=4):
  s=dict(zip(['A','B','C','D'],states));assert minimum_steps(t,s)==minimum_steps(r,s)


def test_optional_tree_does_not_change_calls(tmp_path):
 base=Path(__file__).resolve().parents[1]/'examples';msa=base/'MSA.fasta';gb=base/'reference.gbk'
 ids=[r.id for r in SeqIO.parse(msa,'fasta')];p=treefile(tmp_path,'('+','.join(n+':1' for n in ids)+');')
 analyze(msa,gb,tmp_path/'plain')
 analyze(msa,gb,tmp_path/'with_tree',tree=p)
 for name in ['variants.tsv','variant_effects.tsv','consequences.tsv','annotation_checks.tsv','joint_codon_effects.tsv','counts.json']:
  assert (tmp_path/'plain'/name).read_bytes()==(tmp_path/'with_tree'/name).read_bytes()
 m=json.loads((tmp_path/'with_tree/tree_summary.json').read_text());assert not m['directed_branch_mutations_inferred']
 assert m['site_counts']['columns_excluded_gap_or_ambiguity']>0


def test_output_keeps_unknown_lengths_unknown(tmp_path):
 from phagevar.phylogeny import write_context
 from Bio.SeqRecord import SeqRecord
 from Bio.Seq import Seq
 p=treefile(tmp_path,'(A,B,(C,D));');t,m=load_tree(p,['A','B','C','D'])
 rs=[SeqRecord(Seq(s),id=n) for n,s in [('A','A'),('B','A'),('C','G'),('D','G')]]
 write_context(t,m,rs,[1],tmp_path/'output')
 t2,m2=load_tree(tmp_path/'output/tree_used.nexus',['A','B','C','D'])
 assert m2['missing_branch_lengths']==m['missing_branch_lengths']


def test_midpoint_output_roundtrip(tmp_path):
 from phagevar.phylogeny import write_context
 from Bio.SeqRecord import SeqRecord
 from Bio.Seq import Seq
 p=treefile(tmp_path,'(A:10,B:1,(C:1,D:1):1);');names=['A','B','C','D'];t,m=load_tree(p,names,rooting='midpoint')
 rs=[SeqRecord(Seq(s),id=n) for n,s in [('A','A'),('B','A'),('C','G'),('D','G')]]
 write_context(t,m,rs,[1],tmp_path/'output')
 t2,m2=load_tree(tmp_path/'output/tree_used.nexus',names,rooting='as-provided')
 assert m2['parser_rooted_flag']
 for a,b in combinations(names,2):assert t.distance(a,b)==pytest.approx(t2.distance(a,b))
