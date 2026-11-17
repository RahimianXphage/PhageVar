# Validation record and scope

Engine 0.16.0a0 has 21 frozen Python modules. Source hashes are in
FROZEN_ENGINE_SOURCE_SHA256.json and are checked by tools/verify_source.py from the
repository root. The GitHub-layout preparation preserves those modules.

The retained release validation records are under validation/. They refer to the
prior source-distribution layout; their source build and CI parse results are
historical preparation evidence, not a hosted execution of this repository workflow.
The GitHub-layout preparation record is GITHUB_PREPARATION.json.

| Evidence | Supported interpretation |
| --- | --- |
| Fresh full Linux suite: 282 passed, zero skipped | Regression consistency with optional pywfa installed |
| User synthetic demo on Windows and WSL | Selected platform installation and interface behavior |
| User Seq111 replay: ten table checks match on both platforms | Candidate representation reproducibility; uncertainty retained |
| User U136B: 17/17 event and 15/15 coding occurrences per alignment | Five-isolate paper concordance, not a new holdout or genome-wide accuracy |
| User fresh WSL SnpEff comparison | 29 coding terms, 22 explicit AA pairs and 16 indel families/prefixes agree in declared scopes |

Local JSON snapshots are under validation/local_evidence/. Repeated settings and
platforms refer to the same samples. Counts of events, effects, genes and biological
specimens are not interchangeable. Ambiguity, unsupported effects and model differences
remain explicit; no pooled general accuracy is calculated.

BENCHMARK_STATUS.md describes the earlier T3, phiX174 and Yuan panels. Their primary
denominators remain in BENCHMARK_MATRIX.tsv; the original consolidated snapshot is
under historical/. Those panels were not all newly rerun on the user's computer.

Full native Windows regression, optional aligner portability, independent biological
breakpoint truth, large-run resource limits and general original-spec compliance are
not established by the current records. The CI configuration is prepared and its YAML
is checked locally, but hosted status remains pending until the actual repository runs it.
