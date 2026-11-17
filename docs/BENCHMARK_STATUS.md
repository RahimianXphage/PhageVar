# Benchmark evidence status

Current as of 16 November 2026. Engine 0.16.0a0.

| Panel | Evidence | Local execution status |
| --- | --- | --- |
| Seq111 | Candidate representation and sensitivity, not truth | WSL and Windows passed; review flags retained |
| U136B | 17/17 event occurrences; 15/15 coding occurrences | WSL and Windows passed; same five isolates |
| Controlled SnpEff SNVs | 29/29 eligible coding terms; 22/22 explicit AA pairs | Fresh WSL build/annotation passed; Windows comparator untested |
| Controlled SnpEff indels | 16/16 broad families and protein prefixes | Fresh WSL annotation passed; two views of same sixteen events |
| T3 local DNA | Earlier 24/24 source-consistent; 25/25 DNA-derived protein cases | Retained earlier evidence, no new user-local run claimed |
| Bons phiX174 | Earlier 671 substitution variant genotypes and 212 insertion-bearing genotypes | Same study; retained evidence, no new user-local run claimed |
| Yuan assemblies | Earlier 2/2 genomes, 52/52 conditional protein pairs | Retained evidence; experimental breakpoint accuracy not scored |

Do not pool these endpoints into an accuracy percentage. Unknown or unsupported
cases remain explicit. Software concordance and exact assembly replay are not
independent biological truth. Repeated settings/platforms are not new specimens.

See VALIDATION_SCOPE.md and validation/local_evidence/ for the current detailed record.
BENCHMARK_MATRIX.tsv preserves the original panel denominators. Historical reports
and their original pending-status flags remain under historical/; the newer local
reports supersede only the specific execution statuses documented here.
