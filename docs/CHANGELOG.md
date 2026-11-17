# Distribution changes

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
