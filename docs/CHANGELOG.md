# Distribution changes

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
