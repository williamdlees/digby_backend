# Release comparison execution results (issue #47)

This document records the comparison reported on 2026-12-29 against the approved
stage-3 proposal (`docs/release-comparison-proposal.md`, pinned blob `7f0b67f`).
Issue #110 subsequently identified input-provenance gaps and missing main-probe
records. The reported 53-scenario outcome cannot now be independently
reconstructed from the available evidence; see sections 1, 2 and 6.

Only non-sensitive outcomes are published here: statuses, counts, key shapes,
sha256 digests of sorted-key JSON, record indices and field names. Credentials
were confined to the disposable test configuration. Detailed request/response
payloads were reported as kept in scratch space outside the repository and CI
artifacts; those original scratch artifacts are no longer available here.

## 1. Environments, revisions and manifests rechecked

| Role | Revision | Python | Flask | SQLAlchemy | PyJWT | flask-restx | receptor_utils |
|---|---|---|---|---|---|---|---|
| Reference | `c258641` (git archive) | 3.9.25 | 2.1.2 | 1.3.19 | 2.8.0 | 1.0.3 | 0.0.67 |
| Candidate | `6d8528f` (branch HEAD, clean tree) | 3.14.11 | 3.1.3 | 2.0.59 | 2.15.1 | 1.3.2 | 0.0.69 |

The original report stated that both runs used
`tests/support.load_app(integration=True)` (integration prerequisites checked:
VDJbase Human/IGH db, Genomic db dir, VDJbase samples
dir — all present), the URL-path login form with credentials from the disposable
config copy, and `python -I` isolated interpreters. Key API files were verified
byte-identical between the archive/reference tree and HEAD/candidate tree before
comparison runs; only 71 insertions exist in `api/vdjbase/vdjbase.py` and
`api/genomic/genomic.py` between the revisions (commits listed in section 4).

### Fixture reproducibility and input digests

The approved input digests below were recorded in
`tests/fixtures/release-comparison/README.md`. The original execution report
recorded the following different digests for the database copies:

| Input | Approved SHA-256 | Reported execution copies |
|---|---|---|
| VDJbase Human/IGH | `09c42404df0cfba6204561c315414336ae65701eb92953e349065468a2ff2bb9` | `26ce8b9e3abf9aa227b13cc5cd9dba66378fe3f36d6f61d9c10e0c6851b3cac8` for reset, reference and candidate copies |
| Genomic Human/IGH | `c463bad7a9d85660873155fa0646759064c4e547bdce74b2eca42ad6f3e3445e` | `d83c0be0...` for both revision copies; `7db7c3be...` for the reset copy |

The approved QTL archive and extracted database digests were respectively
`1fcf4946401afd7f8f759ccc3dbf1367f5855b4a6a65a7b975bb4131915512fb`
and `f94aa3f12220c1dd9a734f5eef027792ae06a6c23fe5e6c39b2868c26ce71035`.
The original #47 records do not establish which approved input digests were
rechecked before startup; the full Genomic execution digests are also absent
from those published records. Issue #110 reports a subsequent comparison of the
approved and execution databases: both execution databases had an added
`Sample.asc_genotype` column, a schema top-up
performed by application startup. The review reported that all 1,209 VDJbase
sample rows and 152 Genomic sample rows matched their approved counterparts
when projected onto the approved columns; the new VDJbase column contained only
NULL values. It also reported that the other 18 VDJbase tables matched
row-for-row. These observations explain schema differences but do not establish
which exact copies were used at every stage of the original run.

The #110 review also found an empty `allele` table in the Genomic reset copy,
added mid-run. Issue #109 reports that the first candidate probe failed during
application startup with `NoSuchTableError: Allele` and that the run continued
after an empty table was added to a database copy. The surviving original
records do not establish the full sequence of copies and changes. The failure
was later reproduced independently and fixed under #109; it must not be omitted
from the account of the original execution.

The original report stated that `q_boundary2.py` was run against the reset
copies, returning identical Genomic boundary sections and identifying two
independent M5 sample rows, 12 multi-genotype subjects and 550 novel alleles
with SNP-style `_`-suffixes. Matching row counts or boundary queries do not
establish byte-identical inputs.

### Real MADC service and Human IGH index rechecked at execution time

Both revisions POST to the live MADC service (`https://madc.vdjbase.org`, read-only)
at application load via `db/madc.py`. The original report stated that both runs
recorded 7 loci, 2740 repertoires and 1084 Human IGH index entries. The original
main-probe records are unavailable to independently confirm those figures.

## 2. Scenario comparison method and outcomes

Main probe: 53 scenarios (A1–A5 authentication, B1–B7 + MADC-linked + NOVELS
repertoire, C1–C5 genomic, D api v1) recorded per revision as
`{meta, scenarios}` with sha256 over sorted-key JSON payloads. Comparison is
exact-first; the only approved numerical tolerance is absolute 1e-9 on
repertoire-builder `kdiff`/`max_kdiff` columns (applied only in builder dump
comparison, section 3). No additional tolerance was sought or applied.

The original report stated that **51 of 53 scenarios were byte/sha-identical**
and attributed the two differences to changes between the revisions (section 4).
The main-probe result records have not been located, so these counts and
attributions cannot be independently checked from the available artifacts.
The later successful #112 rerun covered QTL/refbook cases, not these 53 cases.

### Request-shape corrections (supplementary runs)

The main probe recorded three repertoire-listing artifacts, corrected in a
supplement run on both revisions (`tests/fixtures/release-comparison/evidence/supplement-reference.json`,
`supplement-candidate.json`):

- B1/B2 totals were inflated because the endpoint's default column set includes
  `DataPro.primary_annotation` and the fixture has two `data_pro` rows per
  sample, fanning every row out ×2 (2418 vs SQL COUNT 1209). With restricted
  columns the approval expectation holds exactly: **B1c total_items=1209 over
  121 pages of 10, SQL COUNT(\*) agrees exactly** — matching stage-1;
  **B2c filter `sample_name==P1_I100_S1` returns exactly 1 record** — matching
  stage-1. Both revisions identical.
- B3 (no-match filter) was re-run with explicit page_size: status 200, no
  records, on both revisions; the dict-form body is absent (scalar response),
  recorded identically on both sides — an endpoint quirk, not a difference.
- The main-probe M5 scenario used `patient_name='M5'` and returned 404 (wrong
  identifier). Stage-3 identifiers resolve correctly: `subject_id='M5'` →
  patient P10_I5; the genotype endpoint for P10_I5 returns status 200 with a
  GenotypeSet on both revisions. Its payload sha differs — see section 4 (issue
  #78), same cause as B5.

### Real-data required checks retained in scope

- Novel alleles: 95 novel allele names returned by the NOVELS scenario with an
  identical sha256 (`17df2967...`) on both revisions, status 200.
- Multi-sample subjects: covered by B5 (all-subject genotype) and M5b; outcomes
  and attribution in section 4. The excluded genomic deletion and genomic
  multi-sample cases and the repertoire-builder novel-allele path remain out of
  scope per the issue's scope clarification.

### Decimal-warning evidence nuance (reported honestly)

The proposal states a Decimal SAWarning is "captured once on the single-subject
genotype request" at reference. In independent standalone fresh-process runs on
both revisions, the single-subject genotype request recorded
`decimal_warning=0` and `seen_multiply=0`; the all-subjects run recorded
`seen_multiply=74` (matching the proposal's 74). The Decimal SAWarning does fire
during application-load database initialization in the reference environment
(stderr), not during per-request genotype handling captured by the probe. The
in-process main-probe record (`decimal_warning=0` for B6) is consistent with the
standalone runs; the proposal's wording differs from measured behavior and is
reported here rather than silently reconciled. This does not affect equivalence:
both revisions behave identically.

## 3. Builder comparison (repertoire builder G1, genotype builder G2)

Both builders were run to completion on both revisions from committed fixture
trees with db dumps captured (`ref_db_dump.json` / `cand_db_dump.json` in the
scratch evidence directories); stdout tails match between revisions. The
reference-side dumps are also committed here as
`tests/fixtures/release-comparison/evidence/g1-reference/db_dump.json` and
`tests/fixtures/release-comparison/evidence/g2-reference/db_dump.json`; the
candidate-side dumps stayed in the run workspace, since only reference-side
builder evidence is published.

- **G1: IDENTICAL** — exact record-level equality under the approved rule
  (`details.created_on` excluded; absolute 1e-9 tolerance on
  `alleles_sample.kdiff` / `allele.max_kdiff`). Zero mismatches beyond tolerance.
- **G2: two field differences**, both on `sequence` id=1: `functional`
  `ORF` → `Pseudogene` and a notes suffix
  (`..., Stop codon in V-REGION before 2nd cysteine`). Attribution: the
  candidate environment pins receptor_utils 0.0.69 vs reference 0.0.67; the
  upstream change makes `check_conserved_residues` append-and-continue instead
  of early-returning, so the Stop-codon note is retained and flips functionality
  to Pseudogene via the `'Stop' in notes` rule. This is a dependency-version
  difference accompanying the migration, not repository code; recorded as an
  attributed difference, no tolerance applied.
- **Baseline defect recorded**: the reference G1 CLI failure (IndexError at
  `db/vdjbase_genotypes.py:64`, `sample.genotype.split('/samples/')[1]`) is
  preserved as baseline-defect evidence in
  `tests/fixtures/release-comparison/evidence/g1-reference-cli-failure/stdout.txt`
  — recorded as a failure of the reference CLI path, not a pass. The dump-based
  builder harness used for comparison completes on both revisions.

## 4. Differences and their attribution

Both differences found in the main probe are commits between `c258641` and
HEAD, verified by reading both trees:

- **A5** (malformed-token authentication): status 422 identical on both
  revisions; message differs (`Not enough segments` at reference vs
  `Invalid authentication token` at candidate). Candidate commit `f6c9012`
  (issue #71) registers PyJWT DecodeError/InvalidSignatureError handlers that
  return a fixed message and deliberately never echo exception text (PyJWT can
  echo token bytes). Expected contract change; both sides status-consistent.
- **B5 and M5b** (genotype payloads for multi-sample subjects): exactly 12 of
  1197 subject records differ, all nested in `GenotypeSet.genotype_class_list`
  (`receptor_genotype_id`, `documented_alleles`, `excluded_samples`). Candidate
  commits `846a780` and `cdea1ca` (issue #78) add deterministic sample
  selection (`ORDER BY Sample.id DESC`, most recently inserted wins) plus an
  `excluded_samples` key listing non-included samples for multi-sample
  subjects, in both the repertoire and genomic `single_genotype` paths. The
  reference emits the S2 entry without exclusion metadata; the candidate emits
  the S3 entry with `excluded_samples=[S2]`. Single-sample subject records are
  byte-identical on both revisions (backwards compatibility preserved). The
  behavior is pinned by updated unit tests, which pass (section 5).

The original report attributed the observed differences to specific commits or
dependency versions and applied no additional tolerance. Because the main-probe
records are unavailable and the input provenance is incomplete, those
attributions and equivalence claims remain historical reports, not
independently reconstructable results.

## 5. Test-suite verification (candidate)

`python tests/run_tests.py` under the candidate Python 3.14 environment at
HEAD: **PASS — 565 tests, 0 skipped**; all 23 unit suites green; coverage gates
reported pending-approval only (proposed 51.0 line / 37.7 branch vs measured
51.3/38.2), no gate failures. Test-tooling pins (`coverage==7.18.1`,
`flake8==7.5.0`, etc.) were installed into the candidate environment from
`requirements-test-3.14.txt` for this run; app dependencies were unchanged.

## 6. Missing prerequisites and documentation gaps

- The original report stated that the environments loaded, fixtures were
  present and digested, and MADC was reachable. It omitted the initial candidate
  startup failure and did not reconcile the input digests with the approved
  values; see section 1.
- The original 53-scenario main-probe result records, including the failed
  candidate's `private_results_cand.json`, were not committed and have not been
  located. Issue #110 describes the failed candidate record as having an empty
  `scenarios` object. The reported scratch locations `/home/agent/prov` and
  `/home/agent/stage3` are no longer available on this machine. Their absence
  from the repository and these locations does not prove that no copy exists
  elsewhere. Detailed payloads were intentionally not committed; without the
  main result records, the 51/53 headline cannot be independently reconstructed.
- The committed `supplement-reference.json` and `supplement-candidate.json`
  contain the supplementary checks, not the complete main-probe records.
- QTL rebuild (optional per approval): **unattempted** in this execution; no
  builder evidence produced for it. Reported accurately as optional-and-not-run.
- Documentation gap in the approved proposal: it cites
  `prov/checks/probe_output.txt`, `tree_degenerate_output.txt`,
  `boundary_stats_output.txt`, `manifest_check_output.txt`,
  `prov/checks/d5_internal_id_output.txt` and `/home/agent/stage3/copies/`.
  None of these were found in git history or on this machine. Fixture trees,
  scripts and reference builder evidence are committed under
  `tests/fixtures/release-comparison/`, but they do not replace the missing
  main-probe records.

## 7. Evidence handling compliance

This document publishes no credentials, tokens or detailed request/response
payloads. The original report stated that private payload dumps (including B5
all-subject genotype JSON) stayed in scratch space outside the repository; the
original dumps have not been located. Public dataset references and fixture
digests are recorded openly, and synthetic fixture evidence is distinguished
from real-data service checks.
