# GitHub upload instructions

## Exactly what to upload

Create an empty repository named `PhageVar` under the approved account or organization.
Upload **the contents of the extracted PhageVar folder**, not the enclosing ZIP or
the extra PhageVar-GitHub parent folder. At repository root, README.md and
pyproject.toml must be visible beside src, tests, examples, docs, tools, paper and
.github. Preserve the leading dots in .github, .gitignore and .gitattributes. Git is
recommended because file browsers can hide these entries.

The archive is a source repository, not a new engine version. Engine modules remain
identical to frozen 0.16.0a0; demonstration paths and CI/install instructions have been
adapted to the standard repository layout.

| Path at repository root | Purpose |
| --- | --- |
| README.md | Public project landing page and quick start |
| LICENSE | PhageVar MIT license |
| pyproject.toml, MANIFEST.in | Installation, build metadata and source-archive inclusions |
| src/phagevar/ | All 21 engine modules |
| tests/ | Original regression suite |
| examples/ | Original test fixtures; public demo under examples/demo/ |
| run_example.py | Runs the demo with the installed engine and checks expected results |
| requirements-dev.txt, requirements-build.txt | Developer/test and build requirements |
| docs/ | Installation, guide, benchmark scope, frozen hashes and compact validation records |
| tools/verify_source.py | Checks frozen engine module hashes |
| .github/workflows/ci.yml | Prepared Linux regression and Windows demo jobs |
| .github/ISSUE_TEMPLATE/, .github/pull_request_template.md | Issue and contribution templates |
| .gitignore, .gitattributes | Exclusions and consistent source line endings |
| CONTRIBUTING.md | Development and regression instructions |
| paper/VALIDATION_METHODS.md | Manuscript-oriented methods draft, clearly marked as a draft |
| GITHUB_UPLOAD.md, REPOSITORY_STRUCTURE.md | Upload guidance and exact layout |

The methods draft may remain in the repository or move to a separate manuscript
repository later; it must not be represented as a published paper. All files here
are intended source/documentation content, except optional release-only metadata
that requires owner information as described in docs/CITATION.md.

## What must stay outside the source repository

- Local `.venv`, Conda environments, caches, build outputs and generated result folders.
- ZIP releases, wheels, wheelhouse directories and SnpEff JAR/configured databases.
- BAM/CRAM/FASTQ files and full experimental/source benchmark archives.
- Private credentials, tokens and unapproved participant or unpublished data.

Attach the existing `PhageVar-research-alpha-0.16.0a0-rc1.zip` separately as a GitHub
Release asset if the owner chooses to publish it. It provides the frozen installation
wheel and Linux offline dependencies. A complete phage reference database does not
yet exist as a finished release asset. Benchmark archives need their own provenance,
licenses and versioned distribution; source-repository summaries do not replace them.

## Owner information to finalize

Approve software authors/maintainers, contact and repository owner/URL. Then create
and validate a real CITATION.cff using docs/CITATION.md. Add actual Project URLs to
pyproject.toml if desired. Do not upload an invented DOI, placeholder badge, empty
citation or a fabricated hosted-CI result. The code repository can be reviewed before
these details are finalized, but citation/public-release metadata remain pending.

## Recommended Git upload

First create the empty GitHub repository without auto-generating another README,
license or gitignore. In WSL or Git Bash, change into the extracted `PhageVar` root.
Replace the example name, email and account below with approved real values:

```bash
git init -b main
git config user.name "YOUR APPROVED NAME"
git config user.email "YOUR APPROVED EMAIL"
git status --short
git add .
git status --short
git commit -m "Add PhageVar 0.16.0a0 research alpha"
git remote add origin https://github.com/YOUR_ACCOUNT/PhageVar.git
git push -u origin main
```

Review the staged file list before committing. Authentication is handled by your
Git/GitHub setup; never paste credentials into files or commands. If using GitHub's
web upload instead, preserve the exact root layout and confirm that .github files
were included. Do not upload only the repository ZIP as the source tree.

## After upload

Open the Actions tab. The two jobs should run after the push. Inspect actual logs
before marking hosted CI as passed; correct environment failures rather than removing
failing tests. The full Linux suite needs the optional compiled aligner. The Windows
job intentionally checks core installation/demo, not the full optional alignment suite.

Verify the public README renders, its relative links open, package installation works
from the repository, and author/citation information is correct. Only then create an
appropriately labeled research-alpha release. No public repository, push, hosted CI
execution or release publication has been performed by preparation of this archive.
