# Repository structure

Upload the contents of this PhageVar directory at the GitHub repository root.

| Directory | Content |
| --- | --- |
| src/phagevar | Frozen engine modules |
| tests | Original regression tests |
| examples | Test fixtures plus user demo in examples/demo |
| docs | User, installation, citation and validation records |
| tools | Source integrity checker |
| paper | Validation-methods draft |
| .github | CI workflow and issue/PR templates |

## Exact file paths

The generated build outputs, environments and caches are excluded.

```text
.gitattributes
.github/ISSUE_TEMPLATE/bug_report.md
.github/ISSUE_TEMPLATE/feature_request.md
.github/pull_request_template.md
.github/workflows/ci.yml
.gitignore
CONTRIBUTING.md
GITHUB_UPLOAD.md
LICENSE
MANIFEST.in
README.md
docs/BENCHMARK_MATRIX.tsv
docs/BENCHMARK_STATUS.md
docs/BENCHMARK_SUMMARY.json
docs/CHANGELOG.md
docs/CITATION.md
docs/FROZEN_ENGINE_SOURCE_SHA256.json
docs/INSTALL.md
docs/RELEASE_GATES.md
docs/USER_GUIDE.md
docs/VALIDATION_SCOPE.md
docs/historical/BENCHMARK_SUMMARY.json
docs/validation/CI_CHECK.json
docs/validation/GITHUB_PREPARATION.json
docs/validation/SOURCE_BUILD.json
docs/validation/VALIDATION.json
docs/validation/github-built-wheel-demo.log
docs/validation/github-layout-build.log
docs/validation/github-layout-regression.log
docs/validation/local_evidence/seq111_windows.json
docs/validation/local_evidence/seq111_wsl.json
docs/validation/local_evidence/snpeff_wsl.json
docs/validation/local_evidence/u136b_windows.json
docs/validation/local_evidence/u136b_wsl.json
examples/MSA.fasta
examples/demo/MSA.fasta
examples/demo/expected.json
examples/demo/reference.gbk
examples/demo/tree.nwk
examples/make_example.py
examples/reference.gbk
paper/VALIDATION_METHODS.md
pyproject.toml
requirements-build.txt
requirements-dev.txt
run_example.py
src/phagevar/__init__.py
src/phagevar/__main__.py
src/phagevar/alignment.py
src/phagevar/annotation.py
src/phagevar/boundaries.py
src/phagevar/cli.py
src/phagevar/comparison.py
src/phagevar/core.py
src/phagevar/database.py
src/phagevar/effects.py
src/phagevar/haplotypes.py
src/phagevar/integrity.py
src/phagevar/local_support.py
src/phagevar/mapping_stability.py
src/phagevar/msa_qc.py
src/phagevar/ncbi_import.py
src/phagevar/normalization.py
src/phagevar/phylogeny.py
src/phagevar/protein_audit.py
src/phagevar/reporting.py
src/phagevar/review.py
tests/test_alignment.py
tests/test_annotation.py
tests/test_boundaries.py
tests/test_comparison.py
tests/test_core.py
tests/test_database.py
tests/test_effects.py
tests/test_haplotypes.py
tests/test_integrity.py
tests/test_joined_coordinate_reuse.py
tests/test_local_support.py
tests/test_mapping_stability.py
tests/test_msa_qc.py
tests/test_ncbi_import.py
tests/test_neutral_gap_columns.py
tests/test_normalization.py
tests/test_phylogeny.py
tests/test_protein_audit.py
tests/test_regression.py
tests/test_reporting.py
tests/test_review.py
tools/verify_source.py
REPOSITORY_STRUCTURE.md
```
