# Distribution changes

## 0.16.3b0 — 21 December 2026

Beta release promotion (`0.16.3a0` → `0.16.3b0`):

- Synchronized package, runtime, and demonstration version strings to `0.16.3b0` across `pyproject.toml`, `src/phagevar/__init__.py`, `run_example.py`, and `README.md`.
- Regenerated `docs/FROZEN_ENGINE_SOURCE_SHA256.json` for `0.16.3b0`.

## 0.16.3a0 — 20 December 2026

Clean-layout downstream fixes, CLI error handling, PRF multi-junction audit, and adversarial test suite:

- Fixed `--layout clean` compatibility across `comparison.py` (`compare_runs`), `review.py` (`write_review`), and `reporting.py` (`summarize`) by resolving files in both root and `details/`.
- Caught `RuntimeError` in `cli.py` so missing/failing `PRFect` exits cleanly with code 2 instead of a raw Python traceback.
- Updated `visualize.py` to display the PRF audit banner from `run_manifest.json` even when `--prf-predict` is not enabled.
- Updated `prf.py` to scan all short-gap (`<=10 bp`) junctions in multi-part joined CDSs and removed unused `json` import.
- Added explicit `encoding="utf-8"` to JSON reads in `integrity.py`, `comparison.py`, `review.py`, and `reporting.py`.
- Added destructive/adversarial regression suite (`tests/test_adversarial_edge_cases.py`) covering clean-layout tampering, XSS escaping in `report.html`, invalid CLI/tree/MSA inputs, multi-junction PRF, and Unicode round-trips.
- Regenerated `docs/FROZEN_ENGINE_SOURCE_SHA256.json` for all 23 modules in `0.16.3a0`.

## 0.16.2a0 — 20 December 2026

Scientific edge-case handling, phage-scoped PRF auditing, clean output layout, and interactive visualization:

- **Ribosomal slippage & phage PRF (`annotation.py`, `effects.py`, `prf.py`):**
  - Flagged `/ribosomal_slippage` CDSs as `ribosomal_slippage_requires_review` and reported variants in excluded `join` gaps as `ribosomal_slippage_region_variant` instead of `outside_CDS`.
  - Added warnings for unannotated short-gap (`<=10 bp`) same-strand joined CDSs and native `XXXYYYZ` slippery motif auditing (`audit_annotated_prf`).
  - Added optional phage-scoped [PRFect](https://github.com/deprekate/prfect) integration (`phagevar prf --run-prfect`, `analyze --prf-predict`) with `is_likely_phage` guard.
- **Selectable translation tables (`annotation.py`, `effects.py`, `cli.py`):**
  - Added `--transl-table <id|require>`, `--override-transl-table`, and `phagevar tables` so operators can choose genetic codes (e.g. `1`, `4`, `11`, `15`) or leave unannotated CDSs unresolved.
- **Clean output layout & interactive HTML visualization (`core.py`, `integrity.py`, `comparison.py`, `visualize.py`):**
  - Added `--layout clean` (CLI default: top-level `report.html`, `run_summary.md`, `variants.tsv`, `variant_effects.tsv`, `consequences.tsv`, `result_checksums.json`, and technical files under `details/`) alongside `--layout flat`.
  - Added zero-dependency `report.html` generation (`phagevar visualize --run <outdir>`) with inline SVG genome/variant charts and filterable effects table.
- **Testing & integrity:**
  - Added `tests/test_biological_edge_cases.py` covering ribosomal slippage, genetic codes `1`/`11`/`15`/`require`, PRFect output parsing, phage scope guard, clean layout, and HTML visualization.
  - Regenerated `docs/FROZEN_ENGINE_SOURCE_SHA256.json` for all 23 modules in `0.16.2a0`.

## 0.16.1a0 — 12 December 2026

Cross-platform hygiene, edge-case fixes and release-readiness cleanup:

- Fixed Windows TSV writing (`newline=""`, `encoding="utf-8"`) in `local_support.py` and added explicit UTF-8 encoding across TSV/JSON I/O helpers.
- Normalized provenance and checksum relative paths with POSIX separators (`.as_posix()`) in `ncbi_import.py` and `alignment.py`.
- Validated `--tree` / `--tree-rooting` inputs in `core.py` before writing `msa_qc` reports; updated stale `Version 0.1` error message.
- Added empty-sample guards in `reporting.py`, `local_support.py` and `cli.py`, plus symlink check on `db-search --out`.
- Removed unused imports and dead local variables/parameters across engine modules while preserving public/test call signatures.
- Updated `MANIFEST.in` to include `examples/demo/*.json` and `*.nwk`, sanitized local home paths in `docs/validation/local_evidence/snpeff_wsl.json`, updated `.gitignore`, and updated `.github/workflows/ci.yml` (stable action versions and Windows `pytest` run).
- Regenerated `docs/FROZEN_ENGINE_SOURCE_SHA256.json` for `0.16.1a0`.

## rc1 — 16 November 2026

English release candidate for engine 0.16.0a0. Includes the existing 282-test regression
suite and original fixtures; a fresh Linux run passes all tests without skips.
Adds a prepared GitHub Actions workflow, developer instructions, validation-methods
draft and explicit release/publication gates. Removes the Persian quick-start from
the main distribution at the user's request. No engine module, engine wheel or
demonstration input changes. The main software bundle remains separate from the
biological benchmark packages and SnpEff distribution.

Source-build metadata now uses an SPDX license expression and explicit license-file
inclusion with setuptools 77 or later. The source distribution includes regression
tests and their example fixtures. The original tested installation wheel remains
unchanged; source builds are checked separately.

The underlying software is still an experimental research alpha. The rc1 label
identifies distribution completeness for review; it does not promote engine maturity
or establish full original-specification compliance.

## r2 — 16 November 2026

Updated local platform evidence and installation guidance. Pinned installer dependencies
to Biopython 1.88 and NumPy 2.5.4. Preserved the unchanged engine and its supported scope.

## Initial research-alpha bundle

Frozen engine 0.16.0a0 with Linux offline dependencies, an artificial example,
installation helper and research-workflow guide. Earlier scientific analyses and
their original limitations are retained separately.
