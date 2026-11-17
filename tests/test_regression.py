from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, SimpleLocation
from phagevar.core import analyze
import csv


def fixture(tmp_path, alternate):
    # Reverse complement is ATGAAATAA: MK*; position 4 T>C makes M K->R *.
    record = SeqRecord(Seq('TTATTTCAT'), id='ref', annotations={'molecule_type': 'DNA'})
    record.features = [SeqFeature(SimpleLocation(0, 9, strand=-1), type='CDS', qualifiers={'gene':['reverse'], 'transl_table':['11']})]
    gb = tmp_path / 'ref.gbk'
    SeqIO.write(record, gb, 'genbank')
    msa = tmp_path / 'msa.fasta'
    msa.write_text('>ref\nTTATTTCAT\n>sample\n' + alternate + '\n')
    return msa, gb


def test_identical_reverse_cds_has_no_consequence(tmp_path):
    msa, gb = fixture(tmp_path, 'TTATTTCAT')
    result = analyze(msa, gb, tmp_path / 'out', 'ref')
    assert result['variant_calls'] == 0
    assert result['consequences'] == 0


def test_reverse_cds_protein_reconstruction(tmp_path):
    msa, gb = fixture(tmp_path, 'TTATCTCAT')
    analyze(msa, gb, tmp_path / 'out', 'ref')
    with (tmp_path / 'out/consequences.tsv').open() as f:
        row, = list(csv.DictReader(f, delimiter='\t'))
    assert row['protein_ref'] == 'MK*'
    assert row['protein_alt'] == 'MR*'


def test_iupac_is_unresolved_and_not_snv(tmp_path):
    msa, gb = fixture(tmp_path, 'TTATTKCAT')
    result = analyze(msa, gb, tmp_path / 'out', 'ref')
    assert result['variant_calls'] == 0
    assert result['ambiguous_bases_per_sequence']['sample'] == 1
    with (tmp_path / 'out/consequences.tsv').open() as f:
        row, = list(csv.DictReader(f, delimiter='\t'))
    assert row['interpretation_status'] == 'unsupported'
    assert row['term'] == 'unresolved'


def test_insertion_after_shared_gap_has_left_anchor(tmp_path):
    msa, gb = fixture(tmp_path, 'TTATCTCAT')
    msa.write_text('>ref\nTTA---TTTCAT\n>sample\nTTA-G-TTTCAT\n')
    analyze(msa, gb, tmp_path / 'out', 'ref')
    with (tmp_path / 'out/variants.tsv').open() as f:
        row, = list(csv.DictReader(f, delimiter='\t'))
    assert row['class'] == 'insertion'
    assert row['reference_position_1based'] == '3'
