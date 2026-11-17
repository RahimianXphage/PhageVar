from pathlib import Path
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio import SeqIO
folder = Path(__file__).resolve().parent
rec = SeqRecord(Seq("ATGAAACCTGCTTAA"), id="TEST_PHAGE.1", name="TEST_PHAGE", description="Synthetic phage example")
rec.annotations["molecule_type"] = "DNA"
rec.features = [SeqFeature(FeatureLocation(0, 15, strand=1), type="CDS", qualifiers={"gene": ["testA"], "locus_tag": ["testA"], "transl_table": ["11"]}), SeqFeature(FeatureLocation(1, 13, strand=-1), type="CDS", qualifiers={"gene": ["testB"], "locus_tag": ["testB"], "transl_table": ["11"]})]
SeqIO.write(rec, folder / "reference.gbk", "genbank")
(folder / "MSA.fasta").write_text(">TEST_PHAGE.1\nATGAAACCTGCTTAA\n>sample_snv\nATGAGACCTGCTTAA\n>sample_del\nATGAAAC-TGCTTAA\n")
