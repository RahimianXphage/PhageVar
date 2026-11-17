# Contributing

The repository uses a standard src layout: engine code in src/phagevar, original
regression tests in tests, original unit fixtures in examples, and the user-facing
synthetic demo in examples/demo. Run all commands from the root.

Install the development environment using docs/INSTALL.md. Run:

```bash
python tools/verify_source.py
python -m pytest tests -q
python run_example.py --outdir developer-demo
```

Without pywfa, optional alignment tests skip. The recorded full preparation run
included pywfa 0.6.0 and passed 282 tests with no skips on Linux. This does not assert
native Windows support for the optional aligner or full suite. The workflow runs
Linux regression and a Windows core demo; a hosted run is pending publication.

Frozen hashes identify the original 0.16.0a0 modules. Intentional code changes require
versioning, updated hashes, focused regression coverage and a benchmark-impact record.
Do not update hashes simply to conceal an unexplained difference. Documentation edits
do not require regenerating module hashes.

Report issues using the templates. Include a minimal input, exact command, versions,
expected and observed behavior, and relevant warnings. Avoid uploading credentials,
private data, huge BAMs, or entire result archives to issues. Preserve unknown and
unsupported cases; do not remove discordant rows from benchmark denominators.

Build using `python -m build`. MANIFEST.in includes tests and their fixture files in
the source archive. Third-party data/licenses must be reviewed before redistributing
experimental datasets. The prepared repository contains evidence summaries, not the
full benchmark datasets or comparator executables.
