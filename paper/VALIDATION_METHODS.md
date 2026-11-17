# Validation methods and results draft

This is English manuscript material grounded in the archived evidence. It needs
the final study framing, author information, verified bibliography and full source
archive linkage before submission. Numerical endpoints retain their separate units.

## Software and reference processing

PhageVar 0.16.0a0 was evaluated as an MSA-first, command-line research implementation.
The primary input was a nucleotide multiple-sequence alignment containing one
reference whose ungapped sequence exactly matched a single-record GenBank annotation.
Alignment columns were mapped to reference coordinates. Definite single-nucleotide
differences and supported pure gap-run events were reported separately from ambiguous
characters. Supported CDS projections used feature strand and compound-location
semantics and reported each affected overlapping feature separately. Uncertain,
partial or exceptional models retained explicit interpretation statuses.

Independent event consequences were distinguished from combined sample/CDS projections
and supported joint-codon effects. Independent pure-indel normalization was a separate
representation operation; normalized alleles were not composed into a sample haplotype.
Sequence-replay and checksum audits tested computational consistency and integrity,
not biological homology, uniquely located historical events or protein function.

Orientation and start-placement diagnostics used reference-relative sequence anchors.
Strong suspect alignments could block routine analysis. These checks were heuristic,
did not guarantee detection of every rearrangement and did not automatically reverse,
rotate or repair input sequences. Optional trees supplied context without changing
variant calls or establishing mutation direction, selection or fitness.

## Regression and platform checks

The frozen wheel, matching engine source and dependency versions were checked during
packaging. A fresh Linux CPython 3.12 regression run with Biopython 1.88, NumPy 2.5.4,
pytest 9.2.0 and optional pywfa 0.6.0 passed 282 tests without skips. The existing test
suite was recovered from the source archive; it was not constructed retrospectively
to mirror the current result tables. All 21 engine modules retained their frozen hashes.

The user exercised installation and the synthetic demonstration in Ubuntu WSL2 with
Python 3.12.16 and native Windows with Python 3.13.0. Both used Biopython 1.88 and
NumPy 2.5.4. The demonstration contained a reference plus five queries including an
unchanged control, one SNV, one deletion, one insertion and an ambiguous-base case.
No-tree, unrooted-tree and midpoint-rooted runs preserved the selected variant and
consequence tables. These are repeated computations of a fixture, not biological
replicates. The newly supplied CI workflow has not run on a hosted repository.

## Seq111 case study

The original alignment showed strong reverse-orientation diagnostics for the three
non-reference sequences and was blocked. Previously archived candidate alignments
used reversible reverse-complement and cyclic-start transformations for those queries,
while preserving the 29,580-base Seq111 reference. Candidate transformations do not
establish physical circularity or complete physical genome ends. The replay explicitly
used the historical 52-CDS annotation; a separate 42-CDS annotation was not overwritten.

Two candidate MSAs of 29,828 columns produced 6,655 and 6,670 sample/event rows.
They shared 6,585 normalized allele keys with matching multiplicity; 70 and 85 keys
were specific to the respective settings. All 144 evaluated combined CDS comparisons
agreed in translated protein and terms; twelve remained unresolved. Four ambiguous
bases and explicit join/end review guards were retained. Ten output-table checks
matched the frozen baseline on both user platforms. These results demonstrate
representation sensitivity and local reproducibility rather than an experimental truth set.

## U136B evidence panel

Five read-derived consensus genomes were compared with the existing paper-derived
expectations for U136B reference MW598258.1. Two fixed archived alignments were used.
Repeat-equivalent pure deletions were compared after independent left normalization,
with checks that representation changes preserved the literal edited reference.
Coding comparisons checked feature identity, strand, codon position, reference and
alternate codons, amino acids and the core consequence term.

Each setting reproduced 17 of 17 reported event occurrences and 15 of 15 coding
occurrences, with no extra definite or missing expected events in this fixed panel.
Four IUPAC occurrences were retained and one of eight reported combined sample/CDS
rows remained unsupported. Windows and WSL reports agreed. The settings/platforms
refer to the same five isolates and are not additional biological samples.
Reference-filled consensus does not establish genome-wide callability; mixed
haplotypes and unsupported effects were not converted to definitive truth.

## Controlled comparator evaluation

Fresh PhageVar analyses and fresh SnpEff 5.4c database builds and annotations were
performed for the controlled T7/T4 inputs. The comparator JAR checksum was
5e8f75cbf908a33c6fb2e65c81e66fe31236cb21bb0195541c4703d8202c22b3.
The same GenBank records supplied both feature models, with explicit bacterial/plastid
codon-table configuration for SnpEff. Imported CDS lengths and feature identities
were audited. Independent VCF records did not encode combined sample haplotypes.

All 29 eligible coding SNV effect rows agreed on the selected core-term vocabulary.
Twenty-two explicit affected-codon amino-acid pairs agreed; seven start cases lacked
an exact comparator alternate amino acid and were not counted as exact-AA agreement.
Outside-CDS and unresolved rows remained in the audit. Two imported CDS-length
differences were recorded separately from eligible term agreements.

For sixteen independent indel records, broad consequence families and exported protein
prefixes before the first stop agreed under both original and sequence-equivalent
PhageVar placement views. The views represented the same events. Five raw placement
differences and one fine-term change were retained. Prefix agreement was not scored
as full protein identity, and independent records did not test combined haplotype rescue.
The user reproduced the fresh comparator in WSL; native Windows comparator execution
was not assessed. Agreement did not establish superiority of either method.

## Other retained panels and statistical interpretation

Earlier consolidated evidence includes T3 local coding reconstructions (24/24
source-consistent protein cases; 25/25 DNA-derived cases), phiX174 processed genotypes
(671 substitution-bearing genotypes plus one unchanged control and 212 insertion-bearing
genotypes from the same study), and two Yuan deposited mutant assemblies with 52
conditional CDS protein-pair comparisons. Those are retained prior analyses, not newly
executed biological cohorts in this release audit. One T3 source discrepancy, phiX174
boundary uncertainty and unscored biological deletion-breakpoint accuracy remain explicit.

Counts are reported by endpoint without a pooled accuracy estimate. Development-exposed
cases, source-derived expectations, engineered comparator records and assembly replay
provide different evidence. Repeated settings and platforms do not increase the
number of biological samples. No general sensitivity/specificity, phenotype prediction,
selection inference or experimentally established genome-wide breakpoint accuracy is claimed.
