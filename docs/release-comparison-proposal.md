# Release comparison proposal — stage 1 (issue #47)

This is the reference-only proposal that [issue #47](https://github.com/williamdlees/digby_backend/issues/47)
asks for before any Python 3.14 candidate comparison: each in-scope scenario, the dataset or synthetic
fixture it needs, and its expected outcome. The Python 3.9 observations recorded below are evidence for
review. They are **not** approved expected outcomes, they do not approve numerical tolerances, and they
do not claim that release comparisons have run.

No comparison against the Python 3.14 candidate has been performed here, deliberately. Under the
maintainer decisions recorded in issue #47 this stage stops after publishing this proposal, leaving the
issue open with `needs-triage` applied and `ready-for-agent` removed until approval is recorded.

Report testing and background-processing verification are out of scope for #47; the maintainer will test
reports separately.

## Inputs and decisions already approved

These are quoted from the maintainer decision comments on issue #47. They approve inputs and scope only —
never scenarios, expected results or tolerances.

| Decision | Approved content |
| --- | --- |
| Reference revision | `c258641` with the Python 3.9 pins in its `requirements.txt`. Explicitly *not* asserted to match the deployed revision. |
| Candidate revision | `86ee0dd77208dd6d4feed5f69a1dff3ff0c71ee8` with `requirements-python3.14.txt`. Not production deployment approval. |
| Public data source | [digby_data](https://github.com/williamdlees/digby_data) revision `788a870fd7659f6b12c023d9b0ff6b4163ea16cc`. Approves the snapshot, not its sufficiency per capability. |
| Core inputs | `AIRR-seq/Human/IGH/db.sqlite3` and `Genomic/Human/IGH/db.sqlite3`, both passing SQLite `quick_check`. |
| QTL input and build | Build optional; external link or a rebuild are both acceptable. Whichever is used must satisfy the approved schema rule, and an unexecuted build must not be reported as success. |
| Expected QTL schema | The QTL model and its shared mixin at reference/candidate: required tables, columns and constraints; harmless extra tables or columns permitted. |
| MADC service | Real read-only checks against the configured public service; unreachable service or missing Human IGH index is unverified, never a pass. Mocks are not evidence. |
| Execution environment | Sandcastle Linux only. MySQL, Windows development and the deployed Linux stack are not required and are not verified. |
| Out of scope | Report testing; background processing including synthetic broker/worker probes. |

## Environment and data preparation actually executed

These are the facts behind the observations below, recorded so a reviewer can reproduce them.

**Execution environment.** Sandcastle Linux, Python 3.9.25 in conda `digby_backend39` — the environment
described by [the Python 3.9 reference](python-3.9-reference.md). Its frozen manifest was compared
package-by-package against the installed distributions: 109 pins checked, zero version mismatches, one pin
absent (`gitignore-parser==0.1.12`). That is environment evidence, not approval of the manifest as a
deployment configuration.

**Data provisioning.** Every downloaded artifact went into its own new empty directory, writing scripts
were kept outside those trees and passed paths as arguments, and any Python reading them ran with `-I`.
Byte sizes were checked against the GitHub tree listing for the approved revision; `quick_check` returned
`ok` for all three SQLite databases. Independent disposable copies are used for reference runs; a paired
candidate copy has not been provisioned because comparisons are blocked.

**Reference application boot.** The frozen reference revision was materialized with `git archive`, booted in
integration mode against disposable copies of the approved databases, and loaded all three registries plus a
real MADC index (repertoire, genomic and QTL Human IGH present; provider taxon `NCBITAXON:9606`).

**Real external service.** The configured public MADC endpoint answered the POST request that
`db/madc.py` issues during startup with HTTP 200: 2740 repertoires overall, 2422 for the human taxon, of
which 1084 are Human IGH. The required Human IGH index check is therefore feasible rather than unverified,
and no mock was used.

**QTL source and schema.** The externally linked QTL archive (65,355,577 bytes) contained a single SQLite
database of 196,841,472 bytes; `quick_check` returned `ok`. Introspecting that database against the QTL
model at the reference revision found all 12 model tables present, no missing columns and no extra columns,
with only the harmless `sqlite_stat1` bookkeeping table added — i.e. it satisfies the approved schema rule.
The external build path was used for these observations; the optional repository rebuild has **not** been
executed and is not reported as success.

## Scenario proposal

Statuses below mean: **proposed** (needs maintainer approval of dataset selection, expected outcome and
tolerances), **unverified** (prerequisite missing or not executed), or **out of scope**. Observed values are
reference behaviour on the approved snapshot in Sandcastle Linux.

### A. Authentication

| ID | Fixture | Operation | Proposed expected outcome | Observed reference result | Status |
| --- | --- | --- | --- | --- | --- |
| A1 | Synthetic integration account configured in a disposable, non-repository config copy | Wrong password via the login route | Rejected; documented status and public contract, no token issued | 401 with `Unrecognised user name or password` | proposed |
| A2 | Same account, correct credentials | Login | Accepted; access and refresh tokens plus their lifetimes returned | 200, both tokens present, `access_token_lifetime` and `refresh_token_lifetime` keys | proposed |
| A3 | Refresh token from A2 | Refresh route | New access token without re-authenticating | 200 | proposed |
| A4a | Fresh client, no cookie and no Authorization header | Protected repertoire query | Refused; the guard must not open access once credentials are configured | 403 `Unauthorized` | proposed |
| A4b | Same test client immediately after a successful login | Protected repertoire query without an explicit Authorization header | Accepted through the session cookie set by login | 200 with real samples (`access_token_cookie`, `csrf_access_token` cookies present) | proposed |
| A5 | Malformed token string | Protected repertoire query | Rejected in the documented invalid-token family, per the error mapping in `api/restx.py` | 422 | proposed |

A4a and A4b are deliberately separate scenarios. An earlier run recorded a single "unauthenticated" check
returning 200; that was a probe defect, not enforcement being disabled — the same client had already logged
in, so the cookie set by login authenticated later requests. With a fresh client the guard returns 403 as
proposed. Recording both cases keeps the distinction visible rather than normalizing it away.

No credentials, tokens or detailed request/response payloads are published here; credential values live in
the disposable config copy used for the runs and are not committed to this repository.

### B. Repertoire filtering and genotypes

Fixture: `AIRR-seq/Human/IGH/db.sqlite3` from the approved snapshot (1209 samples, 1197 patients, 18
studies). Filter requests use the JSON selector contract documented for the repertoire namespace.

| ID | Operation | Proposed expected outcome | Observed reference result | Status |
| --- | --- | --- | --- | --- |
| B1 | Sample query without a filter, paginated | All samples reachable across pages; counts consistent with SQL | 200, `total_items` 1209 over 121 pages of 10; SQL `COUNT(*)` agrees exactly | proposed |
| B2 | Filter selecting one known sample | Exactly that record | 200, `total_items` 1, matching sample id | proposed |
| B3 | Filter with no match | Empty result set, not an error | 200, `total_items` 0, `pages` 0 | proposed |
| B4 | Selector naming a column that does not exist | Validation failure with a documented status and message | 400 with a "bad filter string" message | proposed |
| B5 | All-subject genotype endpoint | One assembled genotype record per patient | 200, 1197 records, agreeing with the patient count | proposed |
| B6 | Single-subject genotype for a named patient (`P1_I100`) | MiAIRR `GenotypeSet` payload; lookup is by patient name, not patient id | 200 with `GenotypeSet` and its receptor genotype list | proposed |
| B7 | Single-subject genotype for an unknown patient name | Documented empty result rather than a false genotype | 404 | proposed |

Boundary cases the snapshot may not cover — documented novel alleles, multi-sample subjects, haplotype files
and genotype download availability per study — remain unverified and need a dataset decision or additional
data. The scenario list must not be treated as complete coverage on that basis.

### C. Genomic filtering and genotypes

Fixture: `Genomic/Human/IGH/db.sqlite3` (16 tables, 152 patients) plus the snapshot's companion sample and
reference files under `Genomic/samples/Human/IGH`.

| ID | Operation | Proposed expected outcome | Observed reference result | Status |
| --- | --- | --- | --- | --- |
| C1 | All-samples info for Human IGH | Full metadata listing | 200 | proposed |
| C2 | Sequence query, paginated | Sequences reachable and counted consistently | 200, `total_items` 3736 over 748 pages of 5 | proposed |
| C3 | Subject query, paginated | Subjects reachable and counted consistently | 200, `total_items` 152 | proposed |
| C4 | Single-patient genotype (`P25_I1`) | MiAIRR `GenotypeSet` for a genomic patient | 200 with `GenotypeSet` | proposed |
| C5 | All-subject genotype | List of assembled genomic genotypes | 200, list payload per subject | proposed |

Missing-metadata, deletion and haplotype semantics are approved decisions, not assumptions: this proposal
does not invent a multi-sample or deletion contract. Where the snapshot does not exercise those cases they
stay unverified until data or fixtures are provided.

### D. API v1 metadata and validation

Fixture: the same two registries; requests issued over HTTP through the `/api/v1` blueprint.

| ID | Operation | Proposed expected outcome | Observed reference result | Status |
| --- | --- | --- | --- | --- |
| D1 | Species list for a valid dataset type | Ontology entries with taxon id and binomial label | 200, one entry: `NCBITAXON:9606` / `Homo sapiens` | proposed |
| D2 | Datasets for a species | Dataset names with revision date and locus | 200, IGH dataset with a revision date | proposed |
| D3 | Dataset type outside the allowed set | Documented rejection; the observed status is a question for approval | 500 with `dataset type not valid` | proposed, contract to confirm |
| D4a | Subjects with a binomial species token (`Homo sapiens`) | Valid metadata construction and serialization | 200, `subject_datasets` list | proposed |
| D4b | Subjects with the registry key `Human` instead of the binomial | The lookup matches on binomial name, so this is documented behaviour | 500 with `species not found` | proposed, contract to confirm |
| D5 | Sample metadata for a valid sample identifier | Serialized metadata model | Requested with a subject identifier and got 400 `Sample not found`; re-running against a real sample identifier is pending | unverified |

D3 and D4b are candidates for classification rather than silent acceptance: a validation failure answered
with HTTP 500 may be the intended contract or a defect, and only the domain owner can say. This proposal
does not choose.

### E. QTL

Fixture: the externally linked Human IGH QTL database satisfying the approved schema rule, with the
snapshot's annotation BED files and dbSNP table under `QTL/annotation` and `QTL/dbsnp`.

| ID | Operation | Proposed expected outcome | Observed reference result | Status |
| --- | --- | --- | --- | --- |
| E1 | Species and loci with project links | Catalogue of deployed species, loci and projects | 200: Human, IGH, project `P28` | proposed |
| E2 | Ascendant list for the locus | ASC identifiers present in the data | 200 | proposed |
| E3 | Manhattan plot payload | Ordered points carrying variant, position, maf and significance fields | 200, e.g. `igh_24` at position 24 with an asc assignment | proposed |
| E4 | Usage summary for a species | Segment and feature breakdown | 200 | proposed |
| E5 | Variant detail for a bare variant identifier (`igh_61383`) | Variant, contig, position and maf; the identifier is bare and the contig is a separate field | 200 | proposed |
| E6 | Region around that variant | Window of documented size centred on the variant | 200 with a 20000-position window | proposed |
| E7 | Gene summary for the locus | Feature and gene breakdown with scanned count | 200 | proposed |
| E8 | Pairing variants without the required selector argument | Validation failure naming the allowed values | 400, `conditional must be one of P(J\|D), P(D\|J)` | proposed |
| E9 | Search with an empty query | Empty result set rather than an error | 200 with empty variant and gene lists | proposed |
| E10 | Variant lookup route | Needs the exact deployed path and argument shape confirmed; the attempted URL returned a framework 404 page | Framework 404 HTML | unverified |

Significance and threshold classifications, project/source selection semantics and every numerical tolerance
are separate decisions. The floating-point values quoted above are observations, not approved tolerances;
the entries in [tests/gates.json](../tests/gates.json) are proposals with `approved: false` and must not be
quoted as approved migration tolerances.

### F. Refbook

Fixture: the repertoire database's project and sample structure, plus ASC reference data.

| ID | Operation | Proposed expected outcome | Observed reference result | Status |
| --- | --- | --- | --- | --- |
| F1 | Species and loci catalogue | Deployed species and their loci | 200: Human, IGH | proposed |
| F2 | Projects for the locus | Project name, accession, sample count and sources | 200, 19 projects | proposed |
| F3 | Samples for the locus | Sample names with project and source | 200, 1361 samples | proposed |
| F4 | Headline summary | Consistent counts across species, projects and datasets | 200: 1361 samples, 19 projects, 1 dataset, 1 species | proposed |
| F5 | ASCs in the locus | Ascendant identifiers in documented order | 200, 97 ASCs | proposed |
| F6 | ASC overview for a named ASC | Cohort, baseline and novel classification with allele list | 200: total 3, novel 1, baseline 2 | proposed |
| F7 | Sunburst output | Documented level ordering | 200, levels `chain`, `gene_type`, `subgroup`, `asc`, `allele` | proposed |

Project and sample selection rules, ordering guarantees and the significance classification thresholds in F6
need approval. Whether tree outputs are deployed is a deployment question, not answered here.

### G. Database builders

Both repertoire and genomic builders are required for #47 and have **not** been executed — they are
unverified, not passed. The entry points take `<species> <dataset_name>` and build from the current working
directory, expecting an input tree of `<path>/<species>/<dataset>/db.sqlite3` plus `reference/` and
`data.zip`.

| ID | Fixture | Operation | Proposed expected outcome | Status |
| --- | --- | --- | --- | --- |
| G1 | Tiny synthetic repertoire input tree with a known file set | Repertoire builder on disposable inputs | Expected schema and selected stored records, verified by inspection rather than exit status | unverified |
| G2 | Tiny synthetic genomic input tree | Genomic builder on disposable inputs | Same verification standard | unverified |
| G3 | Snapshot QTL inputs | Optional QTL rebuild | Reported as attempted or not executed; never as a successful build if it fails | unverified, optional |

Concrete builder inputs and their expected records need approval before the comparison stage runs.

### H. MADC and external HTTP

| ID | Fixture | Operation | Proposed expected outcome | Status |
| --- | --- | --- | --- | --- |
| H1 | Configured public MADC service | Startup index request, then per-rearrangement lookups used by repertoire genotype composition | Real 200 responses; Human IGH index present | proposed, executed at reference level (1084 Human IGH repertoires) |
| H2 | Same service under the candidate revision | Identical requests, compared against approved expectations | Unchanged contract and membership | unverified, blocked on approval |

An unavailable service or a missing Human IGH index is unverified, not absent or passed. No mock counts as
external-service evidence.

### I. Database service and execution environment

| ID | Fixture | Operation | Proposed expected outcome | Status |
| --- | --- | --- | --- | --- |
| I1 | Disposable copies of the three approved databases on Sandcastle Linux | Startup schema top-up, reads and queries under both revisions | Identical behaviour; SQLite only | proposed for reference, unverified for candidate |
| I2 | Any MySQL check | Not required for #47 | Out of scope; nothing verified here | out of scope |

### J. Excluded capabilities

Report testing and background processing are excluded by maintainer decision. Listing them here so the
exclusion is visible: no report or broker/worker evidence exists in this proposal, and none may be inferred
from it.

## Observations that must not be blessed silently

Recorded as classifications pending review, each an open question rather than an accepted result:

1. **Validation failures answered with HTTP 500.** An unsupported dataset type returns 500 with a message
   body (D3). Whether that is the contract or a defect needs a decision.
2. **Species token shape in API v1.** The lookup matches on binomial name, so the registry key `Human`
   fails where `Homo sapiens` succeeds (D4a/D4b). Documented behaviour or usability gap?
3. **Sample metadata keyed by sample identifier, not subject id** (D5). The scenario needs a real sample
   identifier from the snapshot before its expected outcome can be stated.
4. **Live genotype assembly warnings.** Assembling genotypes on real data emitted repeated "seen multiply in
   genotype" messages alongside a SQLAlchemy `Decimal` storage warning on SQLite. These are candidate
   findings to classify — noise, expected behaviour for this data, or a defect — not something to suppress
   in order to get a clean run.
5. **QTL variant identifier shape.** Identifiers are bare (`igh_61383`) with the contig stored separately; an
   earlier probe prefixed the contig onto the identifier and got 404. The contract is now recorded, and the
   variant-lookup route remains unverified because its deployed path was not confirmed.
6. **Cookie persistence in tests.** A Flask test client that has logged in authenticates later requests via
   cookies. Any auth scenario must state which client state it measures; see A4a/A4b.

None of these is treated as approved, and none was normalized away to make a result pass.

## Prerequisites still missing

Comparisons stay blocked until each of these is recorded:

1. Approval of the scenarios above, their dataset selection and their expected outcomes — including which
   deployed capabilities are required versus genuinely absent.
2. Numerical tolerances with approval references, per floating-point calculation. The gate-spec entries are
   proposals today; no tolerance may be widened to make a failure pass.
3. Builder fixtures and expected schema/records for the required repertoire and genomic builders (G1/G2),
   plus a decision on whether the optional QTL build is attempted (G3).
4. Data or fixtures covering the uncovered boundary cases: documented novel alleles, multi-sample subjects,
   haplotype files, deletion and missing-metadata semantics, genotype download availability.
5. A paired candidate environment: the Python 3.14 revision provisioned with its manifest, plus independent
   reset copies of each dataset for both runs.
6. Confirmation of deployed QTL route shapes (E10) and any refbook tree capability in deployment (F).

Per the acceptance criteria, missing prerequisites are unverified failures of release readiness, not skips.
Only genuinely absent deployed capabilities may be skipped, and only once the maintainer marks them so.

## Evidence handling

This document publishes validation methods and non-sensitive outcomes: statuses, counts and record-shape
observations. Detailed request/response payloads stay outside repository and CI artifacts, credential values
are never published, and the probe scripts and raw evidence JSON used to produce these observations live
outside the repository in disposable directories. Public dataset references are recorded openly; any
restricted data would go to authorized private storage with only approved non-sensitive outcomes published.

## Next step

The maintainer records approval or rejection per scenario row, supplies tolerance decisions, builder inputs
and boundary-case data, and provisions the candidate environment. Once approval is recorded, `needs-triage`
is removed and `ready-for-agent` restored so a later run performs the approved comparisons. Until then issue
#47 stays open, no candidate comparison has run, and release readiness remains unverified.
