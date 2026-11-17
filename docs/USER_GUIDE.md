# PhageVar MSA-first user guide

## What to provide

| Input | Required? | What it changes |
|---|---|---|
| Nucleotide MSA FASTA | Yes for `analyze` | Determines observed differences and reference-coordinate mapping. Alignment quality can change event placement and consequences. |
| Single-record GenBank | Yes | Supplies the exact reference sequence, CDS locations, strands, joined parts and translation settings. Every supported overlapping CDS is assessed separately. |
| Reference FASTA ID | Recommended; needed for ambiguous reference matches | Selects the exact reference record. It cannot override a sequence mismatch. |
| Newick or NEXUS tree | Optional | Adds site-pattern/split context. It does not change variant or consequence calls. Rooting is not required for basic analysis. |
| Parent-contig FASTA/GenBank | Optional | Adds extraction and terminal-boundary review. It does not change the reference sequence. |
| Ungapped genome FASTA | Optional alternative workflow | Enables fixed affine alignment/sensitivity analysis after installing pywfa. It does not resolve homology or automatically correct genome orientation. |
| Local reference catalogue | Optional | Helps find/export locally curated references. The full complete-phage catalogue is not supplied in this bundle. |
| VCF, read depth or BAM | Not direct inputs to this MSA-first workflow | Upstream evidence may inform whether a consensus position is supported. A reference-filled or mixed consensus is not made certain by omission of a VCF record. |

Use the original reference annotation and retain its provenance. Parser validity and biological interpretation checks answer different questions. A validated GenBank can still have partial or exceptional CDS models that the engine reports as unresolved. Overlap alone does not supply missing CDS sequence or establish an otherwise absent start codon.

The engine does not automatically rotate, reverse-complement, rearrange or repair your sequences. Strong MSA problems can block analysis; heuristic diagnostics do not guarantee detection of every inversion or shift.

## Basic analysis

Commands below use the Linux environment path. On Windows, use `.\.venv\Scripts\python.exe` instead; native Windows installation and the demo, Seq111 replay and U136B panel have been exercised in the supplied local reports. The optional alignment dependency and all other CLI commands have not been validated on Windows.

```bash
.venv/bin/python -m phagevar analyze --msa MSA.fasta --genbank reference.gbk --reference-id REF_ID --outdir results
.venv/bin/python -m phagevar run-verify --run results
```

Quote paths containing spaces. Choose a new output directory for every run. `run-verify` checks completed output integrity; it is not a biological quality score.

## Optional tree

An unrooted tree is accepted. Its tip IDs must match all MSA record IDs exactly, including the reference.

```bash
.venv/bin/python -m phagevar analyze --msa MSA.fasta --genbank reference.gbk --reference-id REF_ID --tree tree.nwk --tree-rooting unrooted --outdir results_tree
```

For NEXUS add `--tree-format nexus`. For a root you explicitly want retained, use `--tree-rooting as-provided`. For midpoint rooting use `--tree-rooting midpoint`; branch lengths are required. Midpoint rooting is an assumption, not an independently established ancestral root. No tree is needed to calculate basic SNP/indel effects.

The bundled star tree is fabricated for interface demonstration. To exercise its optional modes without overwriting the first example:

```bash
.venv/bin/python run_example.py --tree unrooted --outdir demo-unrooted
.venv/bin/python run_example.py --tree midpoint --outdir demo-midpoint
```

These modes were checked to leave the example's variant, independent effect and combined-CDS tables unchanged. This is not a test of ancestral-state, selection or phylodynamic inference; those are not implemented here.

## Optional alignment sensitivity

This requires an additional dependency and is not part of the fully offline bootstrap:

```bash
.venv/bin/python -m pip install pywfa==0.6.0
.venv/bin/python -m phagevar sensitivity --fasta genomes.fasta --genbank reference.gbk --reference-id REF_ID --outdir sensitivity_results
```

The FASTA must include the exact reference and unaligned input genomes. The workflow runs two fixed global affine settings and preserves disagreements and unresolved results. It does not choose a preferred alignment. Agreement under two settings does not clear ambiguity, annotation or boundary warnings. This bundle's clean-environment check covers the MSA-first path; optional alignment behavior is documented in the earlier benchmark evidence.

## Read the outputs

Start with `run_summary.md`, then inspect the relevant tables and original input alignment.

| Output | Meaning |
|---|---|
| `variants.tsv` | Definite sample-specific SNVs and pure alignment gap-run events in original coordinates. Unknown bases are not definite variant calls. |
| `variant_effects.tsv` | One-event effects on each affected supported feature. One mutation in overlapping genes can create several rows. |
| `consequences.tsv` | Combined sample/CDS projections using all aligned changes. Do not add these rows to mutation counts. |
| `joint_codon_effects.tsv` | Joint SNV codon effects where supported. Independent single-allele effects can differ from a combined codon effect. |
| `annotation_checks.tsv` | Reference CDS extraction/translation checks and limitations. |
| `msa_qc.json` | Orientation, shift, ambiguity and placement diagnostics; `blocked` prevents normal interpretation. |
| `normalized_variants.tsv` | Independent pure-allele normalization. Effects still use original alignment events; normalized alleles are not combined as a sample haplotype. |
| `boundary_variant_review.tsv` | Reference-end context requiring review. A terminal assembly difference is not automatically a real biological deletion. |
| `haplotype_audit.tsv` | Original-event sequence replay where supported. Exact replay does not establish homology, true breakpoints or historical event decomposition. |
| `result_checksums.json` | Inventory used by `run-verify`. Integrity only. |

An SNV's position is its affected reference base, one-based. A deletion's position is its first affected reference base, one-based. An insertion's position is the count of reference bases before it: anchor 0 is before the first base. These raw events are not automatically a complete VCF/genotype representation.

## Interpreting the example

The reference is artificial, 121 bases long, with two overlapping code-11 CDSs. The MSA contains that reference plus five queries: an unchanged sequence, one SNP, one one-base deletion, one three-base insertion, and one sequence with an `N` in the overlap.

Expected totals are three definite events, six independent feature-effect rows and eight combined CDS rows: six evaluated and two unsupported because of the unknown base. The unchanged sequence has no events. The `N` query also has no definite event, **but is not a verified reference genotype**. Its two unresolved gene projections must remain visible. `review_required` is expected for this example.

## What this research alpha does not establish

It does not predict function, fitness, host range, expression, selection or therapeutic properties. A restored net frame does not prove protein rescue. Allele normalization does not prove unique biological placement. Structural variants, complex haplotypes, programmed translation events and partial CDS models are not comprehensively interpreted.

The complete-phage catalogue and native VCF/GFF3 product workflow remain future work. SnpEff comparisons provide scoped validation evidence, not an installed SnpEff/SnpSift adapter. See `BENCHMARK_STATUS.md` for the completed evidence and its limits.
