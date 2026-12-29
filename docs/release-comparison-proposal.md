# Release comparison proposal — stages 1–3 preparation (issue #47)

This is the reference-only proposal that [issue #47](https://github.com/williamdlees/digby_backend/issues/47)
asks for, continued per the maintainer decisions recorded in the issue comments. Stage 1 published the
scenario inventory at commit `6d103b1`; stage 2 applied every subsequent decision and gathered reference-level
(Python 3.9) evidence for the remaining unverified outcomes (D5, E10, refbook trees). This stage (stage 3)
commits the synthetic builder fixtures and their generator under `tests/fixtures/release-comparison/`,
executes both required builders at the reference revision to capture exact expected records (G1/G2), documents
a deterministic CLI failure honestly instead of discarding it, derives concrete in-scope boundary cases from
the approved public data with SQL, provisions and digest-verifies independent reset copies, and corrects the
stage-2 manifest finding after re-verification. All outcomes remain pending maintainer approval; no candidate
comparison may run from this document.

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
| G1/G2 (repertoire and genomic builders) | Builders are **required**. Fixtures were committed under `tests/fixtures/release-comparison/` and **executed at reference level (`c258641`, Python 3.9)** purely for evidence gathering: G1 completed end-to-end via a documented programmatic driver (the CLI form crashes deterministically — recorded as failure evidence), G2 completed with exit code 0. Exact expected records are captured in the committed `evidence/*/db_dump.json` files. Outcomes remain **pending approval**; this evidence approves nothing and no candidate comparison may run from it. |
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
(`/home/agent/prov`, `/home/agent/stage3`), with probe scripts kept separate from downloaded trees and Python
run with `-I`. Stage 3 additionally commits the synthetic fixture outputs and their build-evidence dumps into
the repository (`tests/fixtures/release-comparison/`) — these contain synthetic data only, no private payloads.

- **Digests** (re-verified at stage 3 against independent copies; full values recorded in the fixture README):
  airr `db.sqlite3` sha256 `09c42404df0cfba6204561c315414336ae65701eb92953e349065468a2ff2bb9`; genomic
  `db.sqlite3` `c463bad7a9d85660873155fa0646759064c4e547bdce74b2eca42ad6f3e3445e`; QTL zip
  `1fcf4946401afd7f8f759ccc3dbf1367f5855b4a6a65a7b975bb4131915512fb` (**correction:** the stage-2 digest
  text truncated the final hex digits as `…1512fb`; the verified value ends `…915512fb`); extracted QTL
  `db.sqlite3` `f94aa3f12220c1dd9a734f5eef027792ae06a6c23fe5e6c39b2868c26ce71035`. All three SQLite
  databases pass `quick_check` = `ok`. The external QTL database is pinned by content digest as required; its
  archive source URL is recorded openly
  (`http://vdjbase-distribution.s3-website-us-east-1.amazonaws.com/db_20260919-112242.zip`).
- **QTL schema verification** (`prov/checks/qtl_schema_check.py`): constraint-level check against the QTL
  model — all required tables, columns and constraints present (UNIQUE via unique indexes, FK targets resolved
  through `table_column`, model constraints enumerated); no missing objects; only the harmless extra table
  `sqlite_stat1`. **Pass.** Harmless extras are permitted by the approved schema rule.
- **Reference environment** (`/home/agent/miniconda/envs/digby_backend39`): Python 3.9.25, SQLAlchemy 1.3.19.
  Verified against the full frozen manifest at reference revision: **109 pins parsed; zero mismatches; zero
  missing**. **Correction (stage 3):** the stage-2 "one missing pin, `gitignore-parser==0.1.12`" report was a
  probe normalization defect — the requirement matches the installed distribution named `gitignore_parser`
  (pip normalizes hyphens; confirmed via `pip show gitignore-parser` → version 0.1.12 present in the
  environment). The complete manifest check now passes fully and the earlier "not satisfied" finding is
  withdrawn as a probe error, not as an environment gap.
- **Candidate environment** (`/home/agent/prov/cand_env`): Python 3.14.10 venv provisioned and verified against
  `requirements-python3.14.txt`: **73 pins parsed; none missing; none mismatched**; core imports succeed
  (flask 3.1.3, sqlalchemy 2.0.59, pydantic 2.14.4, numpy 2.6.0, pandas 3.1.2). Provisioning the environment
  is not a comparison and does not unblock anything.
- **Reset copies (stage 3).** Independent reset copies were provisioned and digest-verified against the raw
  downloads: `/home/agent/stage3/copies/{airr-db.sqlite3, genomic-db.sqlite3, qtl-db.zip,
  qtl-extracted/db.sqlite3}` — all four sha256 values match the digests above. These are independent of the
  raw fetch trees and can serve as reset datasets at execution time; the digests must still be re-checked at
  execution time (recorded as a standing requirement, not a pass). The MADC service was re-checked live at
  preparation time (`https://madc.vdjbase.org/` → HTTP 200) and must be re-checked again when comparisons run.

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

### G. Database builders — fixtures committed and executed at reference level; outcomes pending approval

G1 and G2 are required by the maintainer decision. Stage 3 committed the concrete synthetic fixture trees
under `tests/fixtures/release-comparison/` (with generator `make_fixtures.py`, runner scripts and evidence),
and **executed both builders at the reference revision (`c258641`, Python 3.9.25)** purely to gather evidence.
No candidate comparison was run; nothing here is an approval, and no build success may be claimed beyond what
was actually executed and captured. G3 (optional QTL rebuild) remains **not executed** and is reported as such.

Fixture tree locations (durable, in-repository): `tests/fixtures/release-comparison/vdjbase_fixture/` and
`tests/fixtures/release-comparison/genomic_fixture/`; regeneration via `python3 make_fixtures.py <out_root>`
must produce byte-identical trees.

**G1 — repertoire builder.** Input tree: `reference/gene_order.py` (`LOCUS_ORDER = ["IGHJ4", "IGHD2-2"]`,
`ALPHA_ORDER = ["IGHD1-1"]`, `PSEUDO_GENES = ["IGHD3-9"]`); a single `reference/alleles.fasta` whose duplicate
sequences exercise the `similar` merge path (`IGHJ4*02_03` duplicates `IGHJ4*02`; `IGHD3-9*02` duplicates
`IGHD3-9*01`); a pipe-keyed alias set (`reference/aliases/fake_aliases.fasta`, record key
`alias_fixture|IGHJ4*02_03`); and one sample `P1/P1_F001_S1` with a genotype TSV exercising comma-split
GENOTYPED tokens, the `Del` remap, and an underscore-suffix token (`IGHJ4*02_03` → resolves via similar-ilike
to the stored allele `IGHJ4*02`, raw-token count 0), plus a haplotype TSV with one resolvable (`02_03`) and one
unresolvable (`IGHJ4*02_319AGAGA` → builder warning, no stored record) token row.

Execution evidence (committed: `evidence/g1-reference/`): the build completed **all stages** (`success=True`;
the full stage list is captured in `stdout.txt`). Exact expected records are captured table-by-table in
`db_dump.json`, including:

- Genes: `IGHJ4` (locus_order 0, alpha_order 1), `IGHD1-1` (alpha_order 0), `IGHD3-9` (`pseudo_gene=1`) —
  each ordering path exercised; `IGHD2-2` was declared in LOCUS_ORDER but never referenced by any allele or
  genotype row, so no gene row is created for it (documented behavior).
- Alleles: six rows — three distinct sequences plus the similar merges (`IGHJ4*02` similar `|IGHJ4*02_03|`,
  `IGHD3-9*01` similar `|IGHD3-9*02|`) and three `*Del` rows; `IGHJ4*02` carries `alias_1 = IGHJ4*02_03` from
  the pipe-keyed alias set.
- `alleles_sample`: four rows — `(IGHD1-1*01, kdiff 1, freqs 1/1, count 5)`, `(IGHJ4*02, kdiff 0.25, freqs
  158/158, count 0, total 19)`, `(IGHD3-9*01, kdiff 1, clone 3 / seq 7, count 7, total 11)`, and the `Del`
  allele row with all-zero counts; the underscore token exercises the zero-count path.
- `genes_distribution`: family-frequency division confirmed (IGHD clone-share 0.25/0.75; sequence-share
  0.125/0.875) — the documented single-patient iteration-order quirk does not affect this fixture.
- Single `haplotype_evidence` row with counts `'01 (10), 02_03 (8)'`; relative genotype/stats/report paths
  (`samples/P1/...`) matching the approved reference DB's path form; blank `data_pro` row; `single_assignment`
  stored NULL despite the fixture's `false` value (key-form mismatch in `projects.yml` — documented, not
  fixed). CWD-side artifacts captured: `allele_audit_log.csv` (four sorted rows with duplicated pipeline names
  and the leading-space formatting quirk) and an empty `novels.fasta`.
- **CLI failure recorded honestly** (`evidence/g1-reference-cli-failure/stdout.txt`): at `c258641` on Linux,
  the CLI form (`make_vdjbase_db.py`, `upload_path = os.getcwd()`) crashes deterministically with
  `IndexError: list index out of range` at `db/vdjbase_genotypes.py:64` for every sample with a genotype
  file — the prefix strip leaves `samples/P1/...`, which has no `/samples/` substring for the split. Master
  replaced this with `_strip_ds_dir` (issue #85). The evidence build therefore used `scripts/driver_g1.py`
  (`create_single_database(Job(), 'Human', dataset, cwd + '/', True)` from the fixture cwd) — identical builder
  code, trailing-slash `upload_path` keeps `/samples/` intact through normalization. Comparison runs at
  `c258641` must record this CLI crash as baseline-defect evidence; at candidate `86ee0dd` the fix is present,
  and the behavioral difference between revisions is itself a finding to investigate — never silence either
  revision's behavior.

**G2 — genomic builder.** Input tree: `dataset.yml` without reference assemblies (dummy RefSeq `dummy`, LN:0),
`reference/genomic_fixture.fasta` with a **gapped V-REGION** (`.` markers) and a J-family sequence,
`gene_order.py` (`LOCUS_ORDER = ["IGHJ4", "IGHV3-2"]`), pipe-keyed alias set, empty `bam/`, 93-column
`metadata.csv` (union header verified against the model's required-field sets), and a two-row `annotation.csv`
(one matched allele `IGHJ4*02`, haplotype `h=1`; one novel `IGHJ4*99`, `h=2`).

Execution evidence (committed: `evidence/g2-reference/`): exit code 0; stdout shows reference-set processing,
sample import, the deterministic missing-bam ERROR (`ERROR: 0 bam files found ... at path bam/SMP_FIXTURE_1` →
`contig_bam_path = FixtureStudy/missing.html`), alias processing, and the single `gene_sequence features not
found. falling back to REGIONS` print. Exact expected records in `db_dump.json`, including:

- Genes from `gene_order.py`: `IGHV3-2` (type IGHV, family `'3'`, locus_order 1) and `IGHJ4` (type IGHJ,
  family `''`, locus_order 0) — the family-extraction quirk for J genes is documented.
- Sequences: three rows — gapped V (`functional = 'ORF'` + truncation note; leading dots stripped into
  `sequence` and preserved in `gapped_sequence`), matched J allele (`appearances=1`, `alias_1` stored by the
  post-`|` alias text), novel `IGHJ4*99` (`novel=1`, empty `gapped_sequence`).
- Two feature rows (J-REGION, start=end=0, **null `refseq_id`**); sample-sequence haplotype links 1 and 2;
  ontology JSON parsed (species/study_type/age_unit real identifiers); `synthetic` from empty string → `'0'`
  (the fixture deliberately avoids the documented `'false'.upper()` contains-`'F'` quirk); `data_pro` row
  populated from metadata; study counts `num_subjects`/`num_samples` stay 0/0 in G2 (unlike G1 — documented).
- Deterministic build outputs captured in `build-output/`: `FixtureStudy/missing.html`, the annotation split
  copy `FixtureStudy_I1_S1.csv`, and header-only `Human_dummy.gff3` plus three SAM files (`@HD` +
  `@SQ SN:dummy LN:0`). Header-only output is **by design here**: every `build_gff` writer filters features on
  `Feature.refseq_id == RefSeq.id`, and fixture features carry null `refseq_id`. The real genomic snapshot
  differs — all 4697 feature rows are refseq-linked — so non-empty GFF/SAM output on real data is a
  comparison-time check, not something this fixture can prove.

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
snapshot, refined at stage 3 with read-only SQL over the digest-verified reset copies
(`scripts/q_boundary.py`, `scripts/q_boundary2.py`):

| Case | Real-data coverage (approved snapshot) | Status |
| --- | --- | --- |
| Multi-sample subjects (repertoire) | 12 subjects with >1 genotype-bearing sample (`14711`, `26712`, `29612`, `30512`, `31012`, `34012`, `43113`, `43213`, `M2`–`M5`); concrete in-scope case `M5`: samples `M5_cln` (`P10_I5_S2_genotype.tsv`) and `M5_lesion` (`P10_I5_S3_genotype.tsv`) in the same study — distinct genotype files, expected outcome: two independent `Sample` rows with per-sample `alleles_sample` entries, subject aggregates counting 1 subject / 2 samples, no cross-sample merge | verifiable on real data (B boundary) |
| Novel alleles (repertoire) | 550 rows with `allele.novel=1` — **all** carry SNP-style `_`-suffix names (e.g. `IGHV3-11*01_a152g`, `IGHV3-23*01_a85c`), so the novel+SNP-naming boundary exists in real data; the API novels endpoint `/api/repseq/novels/Human/IGH` returns 95 IGH novel-allele keys; allele-confidence report categories include `Novel AA` (89), `Deletion on other chromosome` (41), `Inferred allele on both chromosomes` (2524) | verifiable on real data |
| Haplotype files | 1214 rows (`by_gene` gene-gene prefixes `IGHD2-2`, `IGHD2-8`, `IGHJ6-*`); haplotype evidence rows cover 650 distinct samples (stage-2's 786 was a different query metric — haplotypes present vs evidence rows; both recorded, neither averaged away) | verifiable on real data |
| Novel genomic sequences | 714 rows with `novel=1` vs 3077 normal (`novel=0, deleted=0`), including deletion/SNP-pattern names (e.g. `IGHV5-10-1*03_c319-_a320-`, `IGHV3-23D*01`) | verifiable on real data (C boundary) |
| Genomic V functionality spread | `Functional` 421 / `ORF` 85 / `Pseudogene` 275 across V-REGION rows; **zero** leading-dot gapped sequences stored, so the fixture's dot-gap ORF path is synthetic-only while the real `ORF` class exists — comparison must not assume one implies the other | verifiable on real data |
| Genomic feature→reference linkage | all 4697 feature rows refseq-linked (unlike the null-`refseq_id` fixture features) → real-data rebuilds must produce non-empty GFF/SAM outputs; header-only fixture output cannot prove this | comparison-time check required |
| Missing-BAM fallback | **zero** `missing.html` rows in the genomic snapshot (all `contig_bam_path` under study `P25/`) — the fixture's deterministic missing-bam ERROR path is synthetic-only coverage, declared not assumed | gap in real data; fixture-covered only |
| Deleted genomic sequences | **zero** rows with `deleted=1` in the genomic snapshot | **gap** — synthetic fixtures (G2) required; semantics unverified until then (the committed G2 fixture does not exercise deletion either; still declared) |
| Degenerate refbook tree | IGHJ2 boundary above (real data) | verifiable on real data (F boundary) |
| Genomic multi-sample subjects | 0 in the genomic snapshot | no real coverage; if a contract exists it needs synthetic fixtures or maintainer data |

**Approved aggregate counts alone do not approve individual allele calls or case membership.** At comparison
time each case above must be asserted per record — exact allele-level and case-level equality against the
reference outcome — never via matching counts alone. Numerics compare exactly first; the only approved
tolerance remains absolute 1e-9 for builder `kdiff`/`max_kdiff`.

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
   outcome (including the nested `contig`/`pos` shape); F tree scenarios and exact expected counts/metrics; and
   G1/G2 fixtures with their executed reference-level evidence records (committed under
   `tests/fixtures/release-comparison/`, including the honest CLI-failure evidence).
2. The **capability/integration checklist** sign-off named in the global gate.
3. Numerical tolerance decisions beyond the approved absolute 1e-9 for builder `kdiff`/`max_kdiff`; all other
   comparisons run exact-first. Entries in `tests/gates.json` remain proposals (`approved: false`).
4. Re-check of digest verification and MADC service state at execution time: reset copies are provisioned and
   digest-verified now (`/home/agent/stage3/copies/`, all four sha256 values recorded), but they must be
   re-verified when comparisons run; MADC answered HTTP 200 at preparation time and must be re-checked live.
5. A decision on G3 (optional QTL rebuild): attempted or not — an unexecuted or failed build is reported as such.
6. Data or approved fixtures for the declared gaps: deleted-genomic-sequence semantics, genomic multi-sample
   subject behavior, and any novel-allele builder path beyond real-data coverage.

## Evidence handling

Unchanged from stage 1 and enforced through stage 3: validation methods and non-sensitive outcomes are published
(statuses, counts, record shapes); detailed request/response payloads stay outside repository and CI artifacts;
credential values are never published and live only in the disposable config copy used for reference runs;
downloaded/untrusted files went into their own new empty directories with scripts kept elsewhere and Python run
with `-I`; public dataset references are recorded openly. Any restricted data would go to authorized private
storage with only approved non-sensitive outcomes published. Stage 3 adds: the committed fixture trees and
evidence dumps contain **synthetic data only** (no donor-derived payloads, no credentials), so publishing them
in-repository is safe under the same rules; build-failure evidence (the G1 CLI traceback) is committed rather
than discarded because an honest failure record is required by the gate.

## Next step

The maintainer records approval or rejection per prepared-for-approval item, signs off the capability/
integration checklist, and decides the remaining prerequisites (execution-time re-verification of reset copies
and MADC, G3, gap fixtures). Once approval is recorded, `needs-triage` is removed and `ready-for-agent` restored
so a later run performs the approved comparisons under the global gate. Until then issue #47 stays open, no
candidate comparison has run, and release readiness remains unverified.
