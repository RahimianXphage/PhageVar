from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import csv,pytest
from phagevar.core import analyze


@pytest.mark.parametrize('reference,query,kind,ref,alt,position',[
 ('AC-GT','A---T','deletion','CG','',2),
 ('A---CGT','AT-GCGT','insertion','','TG',1),
 ('AC--GT','A---GT','deletion','C','',2),
 ('A---CGT','AT--CGT','insertion','','T',1),
])
def test_neutral_columns_do_not_split_events(tmp_path,reference,query,kind,ref,alt,position):
 gb=tmp_path/'ref.gbk';r=SeqRecord(Seq(reference.replace('-','')),id='r',annotations={'molecule_type':'DNA'})
 SeqIO.write(r,gb,'genbank')
 msa=tmp_path/'m.fa';msa.write_text(f'>r\n{reference}\n>q\n{query}\n')
 analyze(msa,gb,tmp_path/'out','r')
 with (tmp_path/'out/variants.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
 assert len(rows)==1
 assert (rows[0]['class'],rows[0]['ref'],rows[0]['alt'],int(rows[0]['reference_position_1based']))==(kind,ref,alt,position)


def test_real_reference_base_separates_insertions(tmp_path):
 gb=tmp_path/'r.gbk';SeqIO.write(SeqRecord(Seq('ACGT'),id='r',annotations={'molecule_type':'DNA'}),gb,'genbank')
 m=tmp_path/'m.fa';m.write_text('>r\nA-C-GT\n>q\nATCAGT\n')
 analyze(m,gb,tmp_path/'o','r')
 with (tmp_path/'o/variants.tsv').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
 assert len(rows)==2 and [r['alt'] for r in rows]==['T','A']
