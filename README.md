# PhageVar

**MSA-first bacteriophage variant and coding-consequence analysis.**

PhageVar is an offline command-line research tool that interprets definite nucleotide
differences in a user-provided multiple-sequence alignment against an exactly matching
GenBank reference. It reports supported SNVs and alignment-gap indels, independent
feature effects, combined sample/CDS projections and explicit uncertainty. Overlapping
CDSs are assessed separately.

**Status:** experimental research alpha, engine **0.16.0a0**. The tested MSA-first
workflow is usable; the full proposed product is not complete. No general biological
accuracy or superiority over another annotator is claimed.

## Install

Tested runtime combinations include Linux/WSL CPython 3.12 and native Windows CPython
3.13. After cloning or downloading this repository, open a terminal in its root,
the directory containing `pyproject.toml`.

Linux/WSL:

```bash
python3 -m venv .venv
.venv/bin/python -m pip install biopython==1.88 numpy==2.5.4 .
.venv/bin/python -m pip check
.venv/bin/python run_example.py
```

Windows PowerShell:

```powershell
py -3.13 -m venv .venv
& .\.venv\Scripts\python.exe -m pip install biopython==1.88 numpy==2.5.4 .
& .\.venv\Scripts\python.exe -m pip check
& .\.venv\Scripts\python.exe run_example.py
```

These source-install commands need internet for dependencies and build tools. Use a
fresh environment path if `.venv` exists. Ubuntu system Python may require its venv
support package; a working Conda Python can be used instead. A separate release ZIP
provides frozen wheels and Linux CPython 3.12 offline dependencies. Large dependency
wheels are intentionally absent from the source repository. Java, SnpEff, MAFFT and
a GPU are not required for the primary MSA workflow.

Existing users with a tested installation do not need to reinstall. More details:
[installation](docs/INSTALL.md).

## Run your own analysis

The MSA must contain the exact reference sequence. Removing its alignment gaps must
yield the same DNA as the single-record GenBank reference. Select the reference by
its exact FASTA identifier. Quote paths containing spaces and use fresh output folders.

```bash
python -m phagevar qc --msa MSA.fasta --reference-id REF_ID --outdir msa-qc
python -m phagevar analyze --msa MSA.fasta --genbank reference.gbk --reference-id REF_ID --outdir results
python -m phagevar run-verify --run results
```

Invoke those commands using the installed environment's Python. If QC reports
`blocked`, inspect and resolve the alignment issue before biological interpretation.
Diagnostics are heuristic; they do not automatically reverse, rotate or repair genomes.
`run-verify` checks output integrity, not biological correctness.

Start reading `results/run_summary.md`. Important outputs include:

| File | Meaning |
| --- | --- |
| `variants.tsv` | Definite sample-specific SNVs and supported pure gap-run events |
| `variant_effects.tsv` | Independent event/feature effects, including overlapping CDSs |
| `consequences.tsv` | Combined sample/CDS projections; not additional mutation counts |
| `annotation_checks.tsv` | Reference CDS extraction/translation checks and limitations |
| `msa_qc.json` | Orientation, placement, ambiguity and other review diagnostics |
| `normalized_variants.tsv` | Independent pure-allele normalization, separate from effect calculation |

The demo writes `demo-results`. It intentionally includes an unknown base:
`review_required` and two unsupported combined CDS projections are expected. It
reports three definite events: one SNV, one deletion and one insertion. An unknown
base is not called as a definite variant or certified as reference.

## Optional inputs

Newick/NEXUS trees may add site-pattern context. Tree tips must match MSA IDs exactly.
Unrooted, explicitly retained roots and midpoint rooting are supported options;
midpoint rooting needs branch lengths. Trees do not change variant calls or establish
ancestral mutation direction, selection or fitness. See [the user guide](docs/USER_GUIDE.md).

An optional ungapped-FASTA alignment workflow needs `pywfa==0.6.0` and may require
a C/C++ toolchain. Its regression tests passed on Linux; native Windows optional-aligner
support is not established. Use your own MSA without installing this dependency.

## Validation

- A fresh Linux run passed **282 regression tests, with zero skips**, including
  optional affine-alignment tests; the original tests and fixtures are included.
- User-run Windows and WSL checks passed the synthetic demo, Seq111 candidate replay
  and U136B five-isolate panel within their documented scopes.
- A fresh WSL SnpEff 5.4c comparison agreed on 29 eligible coding SNV terms, 22 explicit
  amino-acid pairs and 16 indel families/protein prefixes under declared exclusions.
- The CI workflow is supplied. No successful hosted CI run is claimed before deployment
  to the actual repository. No fabricated status badge is displayed.

Biological source concordance, engineered software comparisons, assembly replay and
platform reruns have different counting units. They are not pooled into an accuracy
percentage or counted as new biological cohorts. Full details and retained local
reports: [benchmark status](docs/BENCHMARK_STATUS.md) and
[validation assessment](docs/VALIDATION_SCOPE.md).

## Scope and limitations

Partial/exceptional CDSs, ambiguous sequence, uncertain boundaries and some complex
events can remain unresolved. A restored reading frame does not demonstrate protein
rescue. Normalization does not establish a unique historical breakpoint. Candidate
start shifts do not establish physical genome circularity.

The complete-phage reference collection, general native VCF/GFF3 product workflow,
comprehensive structural/complex-haplotype interpretation and shipped SnpEff/SnpSift
adapter are not delivered by this alpha. The tool does not predict host range,
phenotype, selection, fitness or therapeutic suitability. See [release gates](docs/RELEASE_GATES.md).

## Development and reproducibility

```bash
python -m pip install -r requirements-dev.txt
python -m pytest tests -q
```

Optional-alignment tests skip when pywfa is unavailable. Install it to reproduce
the full Linux suite and report both passes and skips. Source-build checks and frozen
module hashes are documented in [CONTRIBUTING.md](CONTRIBUTING.md).

## Citation and license

MIT license for PhageVar: [LICENSE](LICENSE). External datasets, annotations and
dependencies retain their own terms. Author and repository metadata must be approved
before activating `CITATION.cff`; see [citation instructions](docs/CITATION.md).
No paper, DOI, public repository URL or software citation is invented here.

For paper preparation, [validation methods](paper/VALIDATION_METHODS.md) provides a
draft grounded in the recorded evidence; it is not a completed submission.
