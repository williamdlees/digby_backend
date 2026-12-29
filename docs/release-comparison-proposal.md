# Release comparison proposal — stage 2 preparation (issue #47)

This is the reference-only proposal that [issue #47](https://github.com/williamdlees/digby_backend/issues/47)
asks for, continued per the maintainer decisions recorded in the issue comments. Stage 1 published the
scenario inventory at commit `6d103b1`; this stage applies every subsequent decision, gathers reference-level
(Python 3.9) evidence for the remaining unverified outcomes (D5, E10, refbook trees), prepares concrete
synthetic builder fixtures with derived expected records for review (G1/G2), maps boundary cases against real
public data, and publishes this document for maintainer approval.

**No Python 3.14 candidate comparison has been performed here, deliberately.** The global gate recorded in
the issue comments binds this stage:

> no Python 3.14 candidate comparisons, including comparisons of individually approved cases, may run until
> the maintainer has approved all required inputs, concrete expected outcomes and the capability/integration
> checklist. Preparation may identify and report other missing prerequisites without treating them as passed.

After publishing this document the labels are returned from `ready-for-agent` to `needs-triage` and issue #47
stays open. Blocking dependency: issue #45 is **closed**, so that blocker is satisfied; #47 remains blocked
only on the approval decisions listed below, not on #45.

Report testing and background-processing verification remain out of scope for #47 by maintainer decision.

## Approvals recorded since stage 1

Quoted or summarized from the maintainer decision comments on issue #47. These do not re-open what is
approved; they remove it from the approval queue:

| Decision area | Recorded status |
| --- | --- |
| A1–A5 (auth contracts, including A4a/A4b split) | **Approved.** Observed reference results stand as evidence; candidate runs compare against them. |
| B1–B7 (repertoire filtering and genotypes) | **Approved.** |
| C1–C5 (genomic filtering and genotypes) | **Approved.** |
| D1, D2, D4a (v1 metadata) | **Approved.** |
| D3 (unsupported dataset type) | Contract **approved as HTTP 400** for a validation failure. The reference observation of HTTP 500 is classified as a **baseline defect**; comparisons must record the actual reference and candidate outcomes and never treat the 500 as correct. |
| D4b (`Human` as species token) | Contract **approved as HTTP 400** — `Human` is not an accepted species token. The observed HTTP 500 is likewise a **baseline defect**; record actual outcomes at both revisions. |
| D5 (sample metadata contract) | Approved in general. Concrete expected fields were gathered at reference level this stage and are **prepared for approval** below. |
| E1–E9 (QTL endpoints) | **Approved.** |
| E10 (variant lookup route) | Approved in general: execute the correct route at reference level. Route confirmed and evidence gathered this stage; concrete outcome is **prepared for approval** below. |
| F1–F7 (refbook sunburst) | **Approved**, plus a standing requirement: refbook **tree outputs are required in the deployment**. Representative tree scenarios, dependencies and expected outcomes were identified this stage and are **prepared for approval** below. |
| H1/H2 (MADC real service) | **Approved.** Reference-level evidence stands; H2 runs only after approval of everything else. |
| G1/G2 (repertoire and genomic builders) | Builders are **required**. Concrete synthetic input fixtures, expected schemas and selected output records were prepared this stage and are **pending approval**; the builders have **not been executed** and must not be reported as success. |
| G3 (QTL rebuild) | Optional; not executed; reported honestly as unexecuted. A failed or unexecuted build is never a pass. |

Policy decisions applied throughout this document:

- **Numerics.** Compare exactly first. The only approved tolerance is absolute 1e-9 for repertoire-builder
  `kdiff`/`max_kdiff`; there is no blanket QTL tolerance and none may be widened to make a failure pass. On
  an exact-comparison failure, record it, continue the other tests, and report everything at the end.
- **Boundary cases.** Identify real cases in approved public data where available; use synthetic fixtures for
  gaps; report real-data evidence and synthetic evidence separately; missing cases remain unverified.
- **Warnings.** Investigate genotype-assembly prints and SQLite `Decimal` warnings rather than suppressing
  them (see the investigation findings below).
- **Prerequisites.** Missing prerequisites are reported as missing, never as passed.
- **Credentials and payloads.** Credential values live only in a disposable, non-repository config copy; this
  document publishes statuses, counts and record shapes only, never detailed request/response payloads or
  tokens.

## Environment and data preparation executed for this stage

Recorded so a reviewer can reproduce it. Raw evidence lives outside the repository in disposable directories
(`/home/agent/prov`), with probe scripts kept separate from downloaded trees and Python run with `-I`.

- **Digests** (`prov/digests.txt`): airr `db.sqlite3` sha256 `09c42404…ff2bb9`; genomic `db.sqlite3`
  `c463bad7…3445e`; QTL zip `1fcf4946…1512fb`; extracted QTL `db.sqlite3` `f94aa3f1…71035`. All three SQLite
  databases pass `quick_check` = `ok`. The external QTL database is pinned by content digest as required.
- **QTL schema verification** (`prov/checks/qtl_schema_check.py`): constraint-level check against the QTL
  model — all required tables, columns and constraints present (UNIQUE via unique indexes, FK targets resolved
  through `table_column`, model constraints enumerated); no missing objects; only the harmless extra table
  `sqlite_stat1`. **Pass.** Harmless extras are permitted by the approved schema rule.
- **Reference environment** (`/home/agent/miniconda/envs/digby_backend39`): Python 3.9.25, SQLAlchemy 1.3.19.
  Verified against the full frozen manifest at reference revision: **109 pins parsed; zero mismatches; one
  missing pin, `gitignore-parser==0.1.12`** (declared in `requirements.txt`; not imported anywhere in the
  codebase). Recorded as a finding, **not** as a pass — the manifest is not fully satisfied by the environment.
- **Candidate environment** (`/home/agent/prov/cand_env`): Python 3.14.10 venv provisioned and verified against
  `requirements-python3.14.txt`: **73 pins parsed; none missing; none mismatched**; core imports succeed
  (flask 3.1.3, sqlalchemy 2.0.59, pydantic 2.14.4, numpy 2.6.0, pandas 3.1.2). Provisioning the environment
  is not a comparison and does not unblock anything.
- **Reset copies.** The reference stage ran against disposable copies in `prov/static_tree` (independent of
  the raw downloads). Independent candidate reset copies for both datasets are **pending at execution time** —
  listed as a missing prerequisite, not passed.

Reference-level probe evidence for this stage is recorded in `prov/checks/probe_output.txt`,
`tree_degenerate_output.txt`, `boundary_stats_output.txt` and `manifest_check_output.txt`. Probes ran the
frozen reference application (`git archive c258641`) in integration mode against those disposable copies.

## Scenario status after this stage

Statuses: **approved** (maintainer decision recorded), **prepared for approval** (concrete expected outcomes
gathered at reference level this stage, awaiting maintainer sign-off), **unverified** (prerequisite missing or
not executed), **out of scope**. Observed values are reference behaviour on the approved snapshot.

### A. Authentication — approved

A1–A5 as in stage 1 (wrong password rejected; login returns both tokens and lifetimes; refresh works; fresh
client without cookie/header is refused with 403; logged-in client authenticates via session cookie; malformed
token yields the documented invalid-token family). The A4a/A4b split stays deliberate: an early "unauthenticated
returns 200" observation was a probe defect (cookie persistence from a prior login in the same test client),
not disabled enforcement. Candidate runs compare against these outcomes; no credentials or token values are
published anywhere.

### B. Repertoire filtering and genotypes — approved

B1–B7 as in stage 1, including exact counts agreed with SQL (`COUNT(*)` agrees exactly for pagination totals).
Boundary coverage now documented against real data (see the boundary-case inventory): multi-sample subjects
exist in the snapshot (12), so that case is **real-data verifiable** without synthetic fixtures.

### C. Genomic filtering and genotypes — approved

C1–C5 as in stage 1. Boundary note: the genomic snapshot has **zero rows with `deleted=1`**, so deletion
semantics are not covered by real data there; they remain unverified until synthetic fixtures (G2) are
approved or additional data is provided. Novel sequences are covered by real data (714 rows).

### D. API v1 metadata and validation

| ID | Operation | Status after this stage |
| --- | --- | --- |
| D1, D2, D4a | Species list, datasets, binomial-token subjects | approved (stage 1 observations stand) |
| D3 | Unsupported dataset type | Contract approved: intended HTTP **400**; observed reference 500 = baseline defect; record actual reference/candidate outcomes at comparison time |
| D4b | `Human` species token | Contract approved: intended HTTP **400**; observed reference 500 = baseline defect; same recording rule |
| D5 | Sample metadata for a valid sample identifier | **prepared for approval** — evidence below |

**D5, prepared for approval.** Identifier semantics were confirmed by code inspection (`get_sample_info`
filters `Sample.sample_name`) and executed at reference level: patient `P1_I100` owns exactly one sample,
sample name `P1_I100_S1` (internal sample id `S100`). Request
`/api/v1/airrseq/sample_metadata/Homo%20sapiens/IGH/P1_I100_S1` returned **200** with top-level key
`Repertoire` and inner keys `data_processing`, `repertoire_description`, `repertoire_id`, `repertoire_name`,
`sample`, `study`, `subject`. Using a non-`sample_name` identifier (the internal id, or a subject id in the
sample position) returned **400** at reference level (re-verified during review;
`prov/checks/d5_internal_id_output.txt`). Proposed concrete expected outcome for approval: 200 with
exactly those seven `Repertoire` fields; 400 for identifiers that are not sample names. No payloads published.

### E. QTL

E1–E9 approved (stage 1 observations stand, including the bare-variant identifier contract). **E10 is prepared
for approval** with the evidence below; the stage-1 framework-404 observation is superseded because the route
was confirmed from the application's URL map rather than guessed.

| ID | Operation | Status after this stage |
| --- | --- | --- |
| E10 | Variant lookup route | **prepared for approval** — evidence below |

**E10, prepared for approval.** The deployed route is `/api/qtl/variant_lookup/<string:species>/<path:variant>`
(confirmed from `app.url_map`, not guessed). Request `/api/qtl/variant_lookup/Human/igh_61383` returned
**200** with payload keys `associations`, `dbsnp`, `genotype_counts`, `has_genotypes`, `locus`,
`min_genotype_group`, `n_significant`, `n_tested`, `thresholds`, `variant`. The `variant` key holds a dict:
`{variant: 'igh_61383', contig: 'igh', pos: 61383, maf: 0.223577235772358, gene: 'IGHD1-1', feature:
'intergenic', sub_feature: 'intergenic', distance_to_gene: 2336.0}`; top-level `locus` is `'IGH'`. Recorded
observation worth approval attention: top-level `contig`/`pos` were `None` — the contig and position live
**inside** the `variant` dict, not at top level. An unknown variant (`igh_999999`) returned **404** with a
message body. Numeric values above are observations; no QTL tolerance is approved or proposed here.

### F. Refbook — F1–F7 approved; tree outputs prepared for approval

Standing requirement recorded by the maintainer: refbook tree outputs are required in the deployment (in
addition to the F7 sunburst). This stage identified representative tree scenarios, their dependencies and
concrete expected outcomes, all **prepared for approval**:

- **Selection rule (deterministic).** Representative ASCs must be genes present on both registered sources
  with more than one allele on each source: 90 such candidates exist in the approved snapshot. Rule: most
  combined alleles across the two sources, then alphabetical — chosen **IGHV1-69** (76 airr alleles + 27 genomic
  functional alleles).
  The rule is recorded so candidate-stage selection is reproducible and not re-chosen ad hoc.
- **Representative tree.** `/api/refbook/asc_tree/Human/IGH/IGHV1-69` returned **200** with payload keys
  `asc`, `columns`, `duplicate_groups`, `gapped`, `informative_columns`, `labels`, `linkage`, `merges`,
  `metric`, `order`, `segment`; observed `labels` 81, `merges` 80, `order` 81, `columns` 320, `metric`
  `hamming_gapped`, `gapped` true. Dependencies: both the repertoire and genomic registries must be loaded
  (the tree merges alleles from both sources).
- **Degenerate boundary.** Smallest shared gene by combined allele count is **IGHJ2** (2 airr + 1 genomic
  functional; three genes tie at three combined alleles — `IGHJ2`, `IGHV3-19`, `IGHV3-NL1` — resolved
  alphabetically per the selection rule): returned **200** with `labels` 1, `merges` 0, `order` 1, `columns`
  53, `metric` `edit`, `gapped` false. The metric changes with data shape (`hamming_gapped` vs `edit`) — that
  difference must be compared exactly at candidate stage, not normalized away.
- **Negative case.** Unknown ASC name returned **404** at reference level (observed in the initial probe run);
  a second independent process run re-ran the IGHV1-69 control request and reproduced identical counts.
- Proposed concrete expected outcomes for approval: the exact key sets and counts above at reference level, to
  be compared exactly (first) against the candidate revision.

### G. Database builders — fixtures prepared, builders NOT executed

G1 and G2 are required by the maintainer decision. This stage prepared **concrete synthetic input fixtures**
and derived the expected schemas and selected output records by code inspection of the builder contracts. The
builders have **not been run**; nothing here is a pass, and no build success may be claimed from this document.
G3 (optional QTL rebuild) was **not executed** and is reported as unexecuted.

Fixture locations (disposable, outside the repository): `prov/fixtures/vdjbase_fixture/` and
`prov/fixtures/genomic_fixture/`. Both trees were generated by `prov/checks/make_fixtures.py` from verified
contracts; YAML parses cleanly and the genomic metadata CSV covers all 93 required columns.

**G1 — repertoire builder fixture.** Input tree: `reference/gene_order.py` (`LOCUS_ORDER = ["IGHJ4",
"IGHD2-2"]`, `ALPHA_ORDER = ["IGHD1-1"]`, `PSEUDO_GENES = ["IGHD3-9"]`), `reference/fixture_alleles.fasta`
(four records keyed by IMGT description convention: `IGHD1-1*01`, `IGHJ4*02`, and `IGHD3-9*01`/`IGHD3-9*02`
sharing one sequence to exercise the `similar` merge path), `projects.yml` (a generated study built from the
repository's own `db/vdjbase_airr_schema_defs.csv` YML attribute mappings, with named Samples/Subjects/
Genotype Detections/Sequence Protocol/Tissue Processing objects; sample `P1_F001_S1`, subject `P1_F001`), and
`samples/FixtureStudy/P1_F001_S1/` containing one genotype TSV (`gene=IGHJ4`, `GENOTYPED_ALLELES=IGHJ4*02`,
`k_diff=0`, `counts=10`, `alleles=IGHJ4*02`, `Freq_by_Clone=5;3`, `Freq_by_Seq=7;11`), one haplotype tab
named by the `_gene-` split convention, and ogrdb report/plots files.

Derived expected records (pending approval; from code inspection, not execution):

- `Gene` rows exercising each ordering path: `IGHJ4`/`IGHD2-2` via LOCUS_ORDER membership, `IGHD1-1` via
  ALPHA_ORDER membership, `IGHD3-9` flagged `pseudo_gene`; append-fallback behavior for genes outside both
  lists is a comparison check, not assumed.
- `Allele` rows: three distinct sequences stored (`IGHD1-1*01`, `IGHJ4*02`, `IGHD3-9*01`), with `IGHD3-9*02`
  merged into the existing record's `similar` column rather than creating a fourth row.
- `Study`/`Patient`/`Sample` rows produced from the `projects.yml` mapping (`FixtureStudy`, subject
  `P1_F001`, sample `P1_F001_S1`).
- `Genotype`/`AllelesSample` rows from the TSV: allele `IGHJ4*02` with count 10 and clone/sequence frequency
  series `[5, 3]` / `[7, 11]`; exact column set and value normalization to be confirmed against actual output.
- `HaplotypesFile`/`SamplesHaplotype` rows registered from the haplotype tab naming convention.
- The fixture intentionally contains **no novel alleles**, so `check_novel_confidence`'s novel-dependent checks
  are inert; novel-allele behavior is covered by real data (B boundary), and this gap is declared rather than
  papered over with a synthetic novel case that has not been designed yet.

**G2 — genomic builder fixture.** Input tree: `dataset.yml` (`Reference_set_version`, `Reference_sets`,
`Studies` with the five required per-study keys (`annotation_method`, `annotation_reference`, `metadata_file`,
`annotation_file`, `bam_dir`); no `Reference_assemblies`, so dummy-reference behavior is a
comparison check), `fixture_ref.fasta` (three records, including `IGHV3-16*01` **gapped with `.` markers** —
required for V-sequences — and non-V genes without gaps), `metadata.csv` covering all 93 required_fields
columns (study/patient/sample/tissuepro/seqprotocol/datapro groups; ontology JSON objects for species and
tissue; `NA` values replaced by empty), `annotation.csv` (one row: `FS1`, `F001`, `FixtureGenomicStudy`, contig
`IGH`, positions 1–200, sequence) and an empty `bam/` directory.

Derived expected records (pending approval): reference import assigns genes from names before `*`; the gapped
V-sequence passes `update_genomic_ref` validation instead of raising the V-gap error; metadata CSV produces one
row per required group (`FixtureGenomicStudy`, subject `F001`, sample `FS1`); annotation filtering by
sample/subject/project matches exactly one row (the `missing.html` fallback must not trigger); `build_gff`
output is **pending verification at execution time** — not assumed.

### H. MADC and external HTTP — H1 approved, H2 blocked

H1 reference evidence stands: the configured public service answered the startup index request with 200, with
the Human IGH index present (1084 Human IGH repertoires at the stage-1 timestamp — recorded as a timestamped
observation, to be re-checked at execution time). Unavailability or a missing index would be unverified, never
a pass; no mock counts. H2 runs only after all approvals.

### I–J. Database service and excluded capabilities

Unchanged from stage 1: SQLite-only on Sandcastle Linux (MySQL out of scope); report testing and background
processing excluded by decision and not inferred from anywhere in this document. One **out-of-scope
observation** has been reported as issue #107, not fixed here: a leftover interactive `breakpoint()` at
`api/genomic/genomic.py:350` — present in both the reference revision and current master; it must not fire
during comparisons, but its presence is a defect signal.

## Boundary-case inventory — real data versus synthetic, reported separately

Per the maintainer decision, real-data and synthetic evidence are reported apart; missing cases remain
unverified. Recorded from `prov/checks/boundary_stats_output.txt` against disposable copies of the approved
snapshot:

| Case | Real-data coverage (approved snapshot) | Status |
| --- | --- | --- |
| Multi-sample subjects (repertoire) | 12 subjects with >1 sample (`14711`, `26712`, `29612`, `30512`, `31012`, `34012`, `43113`, `43213`, `M2`–`M5`) | verifiable on real data (B boundary) |
| Novel alleles (repertoire) | 550 rows with `allele.novel=1`; the API novels endpoint `/api/repseq/novels/Human/IGH` returns 95 IGH novel-allele keys; allele-confidence report categories include `Novel AA` (89), `Deletion on other chromosome` (41), `Inferred allele on both chromosomes` (2524) | verifiable on real data |
| Haplotype files | 1214 rows; haplotypes present for 786 distinct samples | verifiable on real data |
| Novel genomic sequences | 714 rows with `novel=1` vs 3077 normal (`novel=0, deleted=0`) | verifiable on real data (C boundary) |
| Deleted genomic sequences | **zero** rows with `deleted=1` in the genomic snapshot | **gap** — synthetic fixtures (G2) required; semantics unverified until then |
| Degenerate refbook tree | IGHJ2 boundary above (real data) | verifiable on real data (F boundary) |
| Genomic multi-sample subjects | 0 in the genomic snapshot | no real coverage; if a contract exists it needs synthetic fixtures or maintainer data |

Snapshot sizes for reference: repertoire database 1197 patients / 1209 samples / 18 studies; genomic 152
patients / 152 samples; 100 gene names shared across both databases.

## Warning and print investigation findings

Per the decision, these are investigated and reproduced, never suppressed:

- **"seen multiply in genotype" prints** originate at `api/reports/genotypes.py:84,137` (via
  `process_repseq_genotype`, imported into the vdjbase namespace). Reproduced at reference level on real data:
  single-subject genotype request for `P1_I100` → **0 prints**; all-subject genotype request → **74 prints**.
  The asymmetry itself is a finding to investigate at comparison time, not to be averaged away.
- **SQLite `Decimal` warning** (`Dialect sqlite+pysqlite does *not* support Decimal objects natively…`) fires
  when DECIMAL model columns are read: captured once on the single-subject genotype request; **not captured**
  on the all-subject request in the same run. Source columns: `max_kdiff`/`kdiff`/`frequency` in
  `db/vdjbase_model.py`. Reference SQLAlchemy is 1.3.19, candidate is 2.0.59 — behavior may legitimately
  differ between revisions; that difference must be investigated during comparison, and neither revision's
  behavior may be silenced to make a result clean.

## Prerequisites still missing (comparisons stay blocked)

Comparisons remain blocked until each of these is recorded — none may be treated as passed:

1. Maintainer approval of the **prepared-for-approval** items above: D5 concrete expected fields; E10 concrete
   outcome (including the nested `contig`/`pos` shape); F tree scenarios and exact expected counts/metrics; G1/G2
   fixtures with their derived expected schemas and records.
2. The **capability/integration checklist** sign-off named in the global gate.
3. Numerical tolerance decisions beyond the approved absolute 1e-9 for builder `kdiff`/`max_kdiff`; all other
   comparisons run exact-first. Entries in `tests/gates.json` remain proposals (`approved: false`).
4. Independent candidate reset copies of each dataset (provisioned at execution time), and re-check of the MADC
   service state at execution time.
5. A decision on G3 (optional QTL rebuild): attempted or not — an unexecuted or failed build is reported as such.
6. Data or approved fixtures for the declared gaps: deleted-genomic-sequence semantics, genomic multi-sample
   subject behavior, and any novel-allele builder path beyond real-data coverage.

## Evidence handling

Unchanged from stage 1 and enforced in this stage: validation methods and non-sensitive outcomes are published
(statuses, counts, record shapes); detailed request/response payloads stay outside repository and CI artifacts;
credential values are never published and live only in the disposable config copy used for reference runs;
downloaded/untrusted files went into their own new empty directories with scripts kept elsewhere and Python run
with `-I`; public dataset references are recorded openly. Any restricted data would go to authorized private
storage with only approved non-sensitive outcomes published.

## Next step

The maintainer records approval or rejection per prepared-for-approval item, signs off the capability/
integration checklist, and decides the remaining prerequisites (candidate reset copies, G3, gap fixtures). Once
approval is recorded, `needs-triage` is removed and `ready-for-agent` restored so a later run performs the
approved comparisons under the global gate. Until then issue #47 stays open, no candidate comparison has run,
and release readiness remains unverified.
