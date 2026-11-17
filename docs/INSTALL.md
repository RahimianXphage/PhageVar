# Installation details

Use the repository root containing pyproject.toml. Source installation needs build
tools and dependencies from the package index. Engine runtime metadata has a nominal
Python minimum of 3.10; the validated runtime combinations are Linux/WSL 3.12 and
native Windows 3.13. Other combinations are not validated by this repository record.

Follow README.md for a new venv installation. If you already have a tested PhageVar
0.16.0a0 environment, retain it and invoke `python -m phagevar ...` there. Do not
overwrite the environment or repeat successful checks merely because repository
documentation has changed.

For developer installation, install requirements-dev.txt and run
`python -m pip install -e . --no-deps`. Run tests with `python -m pytest tests -q`.
For full Linux alignment tests, install pywfa 0.6.0 separately. If the host selects an
unavailable compiler, select an installed C/C++ toolchain through CC/CXX. This optional
build is not required for the MSA entry point.

To build distributable source/wheel artifacts:

```bash
python -m pip install -r requirements-build.txt
python -m build
```

The GitHub source repository does not bundle offline dependency wheels. The existing
research-alpha release ZIP is the offline installation artifact for Linux x86_64
CPython 3.12 and may be attached separately to a release.

Common issues: check the active interpreter for missing modules; use a fresh result
directory; quote paths containing spaces; resolve reference mismatches without editing
DNA to force acceptance; inspect blocked QC; retain unresolved states. On PowerShell,
invoke the venv interpreter directly instead of changing execution policy.
