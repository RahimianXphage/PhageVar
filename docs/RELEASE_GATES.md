# Release and publication gates

## Ready within the tested research scope

The offline MSA-first research alpha, English user/install guides, matching wheel
and source, tiny reproducible example, regression suite, checksum inventory and
dated validation evidence are assembled. Fresh Linux regression testing passes
282 tests without skips. The user's selected Windows/WSL execution reports and
fresh WSL software comparison remain available in docs/validation/local_evidence/.

Existing tested users do not need to reinstall or repeat successful tests. No new
data, terminal command, Galaxy job or Colab run is required for this release audit.

## Owner information needed before public deposition

Supply the approved software author/maintainer names, corresponding contact and
chosen repository location or GitHub owner. Affiliations and ORCIDs should be supplied
as applicable for the manuscript/citation. These cannot be inferred from chat names.
Once identity is approved, create CITATION.cff and repository metadata from those
facts. No author names, DOI, repository URL, badge or publication record is invented.

This archive is not a public GitHub/PyPI/Zenodo release. A repository can be created
and CI run after the destination is supplied and publication is explicitly requested.
Record the actual successful hosted CI result before claiming CI validation.

## Paper work still needed

The supplied methods draft is usable writing material, not a complete submission.
Reconcile every panel with its full original execution archive and source citations,
provide complete bibliographic metadata and final author/contribution statements,
and build manuscript figures/tables from the declared endpoints. Do not invent
phenotype evidence or pool source-concordance percentages into overall accuracy.

For a stronger independent-evaluation claim, freeze a genuinely held-out dataset
and its eligibility rules before analysis. Existing development-exposed panels,
reruns and operating-system repetitions are not an independent holdout. General
deletion-breakpoint accuracy additionally needs independent junction/breakpoint truth.
Such evidence is not mandatory merely to share a clearly labeled alpha, but is
necessary for broader biological-accuracy claims. No experimental dataset is
requested from the user as a prerequisite for the present packaging task.

## Original product specification remains incomplete

| Remaining capability | Completion criterion |
| --- | --- |
| General VCF adapter and annotated VCF | Supported multiallelic/genotype semantics, retained source records, REF checks, audited unsupported classes and round-trip tests |
| General GFF3 annotation adapter | Parent/child feature reconstruction, phase and strand handling, identity checks and equivalent-GenBank fixtures |
| Comprehensive structural/complex-event interpretation | Explicit symbolic/BND semantics, uncertainty intervals, event grouping and tested feature projections without invented protein certainty |
| Complete-phage downloadable database | Frozen accession inventory, completeness/phage criteria, reference hashes, reproducible build, export/index checks and a public versioned archive |
| Shipped SnpEff/SnpSift integration | Explicit optional adapter, supported inputs/versions, failures/provenance and tests; research scripts alone do not satisfy this |
| Broad platform/resource support | Declared input-size limits, larger-panel wall-time/memory measurements and tests for advertised optional dependencies/platforms |

These are real engineering/evidence tasks, not missing documentation that can be
marked complete. Implementing them changes the product scope and needs new tests
and versioned evidence. The current release candidate must not advertise them.

## Immediate next step

The actionable public-release input is owner/author and repository information.
The actionable scientific step is a manuscript plan with explicit claims and a
frozen independent-evaluation design if broader accuracy is intended. Optional
remaining-panel local batches can expand computational coverage, but repeating
completed installation tests is unnecessary.
