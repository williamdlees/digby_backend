# QTL / refbook comparison at Python 3.9 vs 3.14 (issue #112)

The latest comparison, executed 2026-12-30 after the issue #109 fix, produced
**22 PASS, 0 FAIL, 0 UNVERIFIED** against the approved Human IGH public data
and issue #112 scenario list. See the rerun section below for the revisions,
provenance and remaining limitations.

The earlier candidate failed at startup, leaving all 22 scenarios UNVERIFIED.
The maintainer's review also found three defects in the comparison tooling (see
section 5): unverified inputs could pass, scenario lists could shrink to zero,
and candidate-side startup mutations went unrecorded. All three were fixed and
covered by regression tests (`tests/unit/test_qtl_refbook_comparison_tooling.py`).

This document publishes methods and
non-sensitive outcomes only: statuses, counts, key shapes, sha256 digests of
sorted-key JSON payloads, record indices and field names. No credentials and no
detailed request/response payloads are published here or committed to the
repository; full payload dumps stayed in a disposable scratch directory outside
this repo (`/home/agent/comparison-112/evidence/ref/payload-*.json`) and can be
regenerated with the commands in section 6.

## Rerun after issue #109

On 2026-12-30 the comparisons were repeated from fresh inputs against the fixed
candidate `ed34b1d289454e1cb0fe82b869c46a86e314babc`. The reference remained
`c258641007d9542218213acccb4f8d4188e03c5c`. Both revisions were extracted
independently with `git archive` and run sequentially in Ubuntu 20.04 WSL:

| Side | Python | SQLAlchemy | Manifest verification |
|---|---|---|---|
| Reference | 3.9.23 | 1.3.19 | 109 of 109 pinned distributions matched |
| Candidate | 3.14.11 | 2.0.59 | 73 of 73 pinned distributions matched |

Both sides started successfully and executed every approved case: **22 PASS,
0 FAIL, 0 UNVERIFIED**. Statuses, checked facts and SHA-256 digests of
sorted-key JSON matched exactly; no tolerance or metadata exclusion was used.
The new reference payload digests also match the earlier reference run in all
22 cases. The per-case statuses, digests and verdicts are in
[comparison.md](../tests/fixtures/release-comparison/evidence/qtl-refbook-rerun-20261230/comparison.md);
the [comparison JSON](../tests/fixtures/release-comparison/evidence/qtl-refbook-rerun-20261230/comparison.json)
and compact [reference](../tests/fixtures/release-comparison/evidence/qtl-refbook-rerun-20261230/probe-ref.json)
and [candidate](../tests/fixtures/release-comparison/evidence/qtl-refbook-rerun-20261230/probe-cand.json)
records retain the evidence without detailed payloads. Local tree and static
paths in the published probe records were replaced with descriptive labels.

The AIRR, Genomic and QTL database digests before each startup were independently
checked against all three approved digests in section 2; the QTL archive also
matched its approved digest. SQLite `quick_check` returned `ok` for all three.
The QTL annotation and dbSNP archives came from `digby_data` revision
`788a870fd7659f6b12c023d9b0ff6b4163ea16cc`, with SHA-256 respectively
`acb902b85f48b5c6af1e440e394e013e72617359b460e972ccd1d939a608c0a9` and
`9f33de98990c98d836f688f3cab26435b883facf8b2669085775cd67bc1bf067`;
each extracted auxiliary file was checked against both copies. Each side
started from an independent static tree. After startup, the two Genomic and
VDJbase database digests matched across sides, both `Sample.asc_genotype`
top-ups were present, and the QTL database remained unchanged. The live MADC
index summaries matched, including 1,084 Human IGH entries.

The candidate emitted three SQLAlchemy `MovedIn20Warning` warnings during
startup and eight relationship-overlap `SAWarning` warnings when the refbook
mapper was configured. These warnings did not prevent the recorded comparisons;
their effect outside these read-only cases has not been assessed. The reference
emitted two `jsonschema.RefResolver` deprecation warnings during startup.

The comparator checks that the two recorded digest maps match, but does not
itself verify that they are the complete approved set. For this run that
requirement was checked independently against the approved values before
accepting the verdicts. The #47 provenance discrepancy in section 4 remains
unresolved. QTL rebuilding, Celery-driven reports and the deployed environment
were not tested by this rerun.

The sections below retain the historical results for the earlier, unfixed
candidate; their 22 UNVERIFIED verdicts are not the outcome of this rerun.

## 1. Revisions, environments and manifests rechecked at execution time

| Role | Revision | Python | SQLAlchemy | Flask | flask-restx | PyJWT | receptor_utils |
|---|---|---|---|---|---|---|---|
| Reference | `c258641007d9542218213acccb4f8d4188e03c5c` (extracted via `git archive`) | 3.9.25 | 1.3.19 | 2.1.2 | 1.0.3 | 2.8.0 | 0.0.67 |
| Candidate | `6d8528fae27c8de3887d3221c880afb57af56fb1` (extracted via `git archive`) | 3.14.11 | 2.0.59 | 3.1.3 | 1.3.2 | 2.15.1 | 0.0.69 |

Environments: reference `/home/agent/miniconda/envs/digby_backend39`; candidate
`/home/agent/comparison-112/envs/cand314`, a fresh conda environment (Python
3.14.11) provisioned from `requirements-python3.14.txt` for this re-run. Both
were re-checked against their pinned manifests with
`tests/fixtures/release-comparison/qtl-refbook/manifest_check.py` at execution
time: reference 109 pins, candidate 73 pins — zero missing, zero mismatched in
both. The real configured MADC service (`https://madc.vdjbase.org`, read-only)
and the Human IGH index were loaded at application startup on the reference side
and recorded; see section 3.

The revision-to-revision diff touches only `api/` and `db/` (no files added or
removed); `app.py`, `extensions.py` and `tests/support.py` are byte-identical.
`db/vdjbase_db.py` changed in the startup schema top-up (transaction-aware
`connection.begin()` blocks, table-read instead of mapper-bound expression), but
the line that crashes on the candidate side — section 4 — is present verbatim in
both revisions.

## 2. Inputs: approved digests re-verified from fresh downloads

Raw archives were downloaded fresh into a disposable directory
(`/home/agent/comparison-112/raw/`, each archive extracted into its own empty
directory; interpreters run with `-I`): `digby_data@788a870fd7659f6b12c023d9b0ff6b4163ea16cc`
for the airr and genomic databases, and the public QTL archive
`http://vdjbase-distribution.s3-website-us-east-1.amazonaws.com/db_20260919-112242.zip`.

Approved digests re-verified this session (all four match the values recorded in
the stage-3 proposal and in the fixture README):

| Artifact | sha256 |
|---|---|
| airr `db.sqlite3` | `09c42404df0cfba6204561c315414336ae65701eb92953e349065468a2ff2bb9` |
| genomic `db.sqlite3` | `c463bad7a9d85660873155fa0646759064c4e547bdce74b2eca42ad6f3e3445e` |
| QTL zip `db_20260919-112242.zip` (65,355,577 bytes) | `1fcf4946401afd7f8f759ccc3dbf1367f5855b4a6a65a7b975bb4131915512fb` |
| extracted QTL `db.sqlite3` | `f94aa3f12220c1dd9a734f5eef027792ae06a6c23fe5e6c39b2868c26ce71035` |

Each side got its own independent, freshly rebuilt static tree under
`/home/agent/comparison-112/runs/{ref,cand}/static` (layout:
`study_data/{VDJbase,Genomic}/db/Human/IGH/db.sqlite3`, matching empty
`samples/` dirs, `QTL/db/Human/IGH/db.sqlite3`, `QTL/dbsnp/`, `QTL/annotation/`),
digest-verified against the approved values before every probe run. This matters:
application startup mutates the VDJbase and Genomic databases in place (schema
top-up), so a tree that has already been booted once is not pristine; both trees
were rebuilt from the verified raw copies immediately before each run, and the
runs were strictly sequential (reference first, then candidate) so the MADC
conditions were identical within minutes of each other.

F6's ASC (`IGH-D1-1`, total 3 / novel 1 / baseline 2 across the airr+genomic
union) was selected deterministically with
`qtl-refbook/select_f6_asc.py <airr-db> <genomic-db>`: 4 candidates exist in the
approved snapshot, the alphabetically first is `IGH-D1-1`; the selection rule is
documented in the script and recorded here so the choice is not re-derived
silently.

## 3. Reference side: 22 approved scenarios executed and recorded

`qtl-refbook/probe_qtl_refbook.py` drives all 22 approved scenarios (E1–E10b,
F1–F7, T1–T3) through `tests.support.load_app(integration=True)` against the
reference worktree and its fresh static tree. Integration prerequisites passed:
Human IGH provider present, madc_index present, all three database files on disk.
Startup emitted 2 `DeprecationWarning` categories (jsonschema `RefResolver`) and
a 0-byte stdout log; no startup error.

Provenance recorded in `probe.json`: pre-startup digests of all three SQLite
files equal the approved values; post-startup, only the VDJbase and Genomic
databases changed (`asc_genotype` added to their `Sample` tables — confirmed via
`PRAGMA table_info`, both `true`; new digests `26ce8b9e…` / `d83c0be0…`), while
the QTL database stayed byte-identical to the approved value
(`f94aa3f1…`) — it has no `Sample`/`Allele` tables, so the top-up skips it, as
designed. MADC index summary recorded: `NCBITAXON:9544 {IGH:106, IGK:106,
IGL:106}`, `NCBITAXON:9606 {IGH:1084, IGK:156, IGL:156, TRB:1026}`.

Per-scenario outcomes (status matched the approved expectation for all 22;
`payload_sha256` is sha256 over sorted-key JSON):

| Scenario | Status | Expected | sha256 (12 hex) | Recorded facts |
|---|---|---|---|---|
| E1 species_and_loci | 200 | 200 | `b2630d75a103` | Human projects `['P28']`, loci `['IGH']` |
| E2 ascs/Human/IGH | 200 | 200 | `9a43cdd4cb46` | key shape as approved |
| E3 manhattan | 200 | 200 | `4934fcaceb74` | 9,402 points, positions ascending |
| E4 usage_summary/Human | 200 | 200 | `aa2264d5bdc1` | key shape as approved |
| E5 variant/Human/IGH/igh_61383 | 200 | 200 | `dbb24595dfc6` | key shape as approved |
| E6 region (default window) | 200 | 200 | `ecf1bc002a40` | window keys, 20,000 bp default |
| E7 gene_summary/Human/IGH | 200 | 200 | `74cf8e5bc036` | key shape as approved |
| E8a pairing_variants bad conditional | 400 | 400 | `02ed69883ef1` | message contains "conditional must be one of" |
| E8b pairing_variants P(J\|D) | 200 | 200 | `106f3f57ec33` | key shape as approved |
| E9 search/Human q="" | 200 | 200 | `4f3b9ccb16e6` | empty result shape, before species check |
| F1 summary root | 200 | 200 | `47fbf79ef58a` | key shape as approved |
| F2 projects/Human/IGH | 200 | 200 | `75b8c10bb629` | 19 projects |
| F3 samples/Human/IGH | 200 | 200 | `2a1b90ec90ef` | 1,361 samples |
| F4 summary counts | 200 | 200 | `91aa62bfbf7d` | 1,361 / 19 / 1 / 1 |
| F5 ascs_in_locus | 200 | 200 | `1cec4f7fc46a` | 97 ASCs, sorted, no orphan names |
| F6 ascs_overview IGHD1-1 | 200 | 200 | `2cd7d4c4766a` | total 3 / novel 1 / baseline 2 |
| F7 sunburst | 200 | 200 | `4016ba453859` | levels constant chain→gene_type→subgroup→asc→allele |
| T1 asc_tree IGHD1-1 path | 200 | 200 | `0e46c284392b` | `columns` = 320 (int), linkage complete |
| T2 asc_tree path 2 | 200 | 200 | `bfe7e124640a` | `columns` = 53 (int) |
| T3 unknown ASC | 404 | 404 | `49b765fedb9b` | "No sequences for …" message present |
| E10a variant_lookup igh_61383 | 200 | 200 | `dbb24595dfc6` | variant dict key set as approved |
| E10b variant_lookup igh_999999 | 404 | 404 | `f39070d536f5` | "No such variant: igh_999999" |

Numerical values were compared exactly first; no tolerance was applied anywhere
(no unapproved tolerance was sought or used). The reference side is recorded
(`status: RECORDED`) but records nothing by itself as a pass — a pass requires
the candidate side to produce a byte-identical payload, which did not happen.

The re-run after the tooling fixes reproduced every payload sha256 in this table
byte-for-byte (verified against the pre-review evidence committed in git history),
so scenario execution on the reference stack is deterministic across runs; only
the candidate-side record changed, gaining the post-startup digests described in
section 4.

## 4. Candidate side: blocked at application startup — all 22 scenarios UNVERIFIED

The candidate probe (same script, candidate worktree, fresh static tree, same
MADC conditions) failed during `tests.support.load_app(integration=True)`: the
application import raised

```
sqlalchemy.exc.NoSuchTableError: "Allele"
  db/vdjbase_db.py:134, inside study_data_db_init(...study_data/Genomic/db), called from app.py:63
```

Root cause verified directly this session:

- The approved genomic snapshot has **no `Allele` table in any casing** (its 16
  tables include lowercase `sample`, `sequence_feature`, …; the only name
  containing "allele" is `allele_aliases`). The airr snapshot does have lowercase
  `allele` + `sample`; the QTL snapshot has neither.
- The startup top-up in `db/vdjbase_db.py` skips databases with no `sample`
  table (the QTL db, correctly), but for databases that do have one it then calls
  `inspector.get_columns('Allele')` **unguarded** (line 134, candidate tree; the
  same line is verbatim in the reference tree — verified by `git diff` between
  the two revisions).
- SQLAlchemy 1.3 returned an empty list for a missing table silently; SQLAlchemy
  2.0 raises `NoSuchTableError`. Empirically reproduced on a fresh copy of the
  approved genomic db: `inspect(engine).get_columns('Allele')` under
  SQLAlchemy 2.0.59 raises; under 1.3.19 it returns 0 columns. So the candidate
  stack cannot boot against the approved Genomic snapshot, deterministically, at
  import time — before any scenario can run.

The subsequent fix for issue #109 guards the `Allele` inspection in the current
code. The historical candidate revision above is unchanged; the comparisons
remain unverified until repeated against a candidate containing the fix.

Per issue #112 rules ("if a required integration cannot be established, report
affected cases as unverified, not passed"), all 22 scenarios are reported
**UNVERIFIED**, and no candidate outcome is claimed for anything. Per the same
rules this was **not** worked around: no code fix was applied to either tested
revision.

With review finding 3 fixed, the failing startup now records post-startup state on
the candidate side too (previously it exited before recording anything). The record
shows the crash happens **after** the `Sample.asc_genotype` ALTER commits: the
candidate's VDJbase and Genomic databases were mutated in place exactly as on the
reference side, ending byte-identical to the reference's post-topup state (post
digests `26ce8b9e…` / `d83c0be0…` on both sides; `Sample.asc_genotype` present in
both), while the QTL database stayed at the approved digest on both sides. Both
sides' pre-startup digests still equal the approved values — the fix changes what
is *recorded* about startup mutation, not when or how much it happens; the prior
run's claim that "only reference databases changed" is superseded: the candidate
startup also mutated its databases before failing, identically.

### Discrepancy note against the issue #47 record (unresolved; flagged for review)

`docs/release-comparison-results.md` (#47) records candidate-side runs at the
same pins (SQLAlchemy 2.0.59 / Flask 3.1.3, Python 3.14) passing with
`load_app(integration=True)` and a Genomic db byte-identical between trees after
startup (`d83c0be0…`). Those disposable artifacts (`/home/agent/prov`,
`/home/agent/stage3`) no longer exist on this machine and cannot be re-inspected,
so the claim can be neither reproduced nor refuted. What is reproducible here:
the approved genomic snapshot (`c463bad7…`, digest re-verified) has no `Allele`
table, and the candidate revision raises at import against it under SQLAlchemy
2.0. If #47's runtime Genomic db differed from the approved snapshot (for
example because its file was rebuilt or normalized during execution), then the
earlier candidate success rested on data that is not digest-verifiable now — a
provenance gap related to issue #110 ("prior probe records were not published").
This is reported, not resolved: whichever explanation holds, the candidate-side
comparison in this issue cannot be claimed from it.

## 5. Comparison outcome and release-readiness gaps

`qtl-refbook/compare_results.py --ref evidence/ref --cand evidence/cand` over the
two `probe.json` records classifies **0 PASS, 0 FAIL, 22 UNVERIFIED** (committed
copy: `tests/fixtures/release-comparison/evidence/qtl-refbook/comparison.json` +
`comparison.md`). Provenance comparison fields recorded this run: pre-startup
digests match across sides (`true`); each side's startup mutations are recorded
per side (`ref_databases_changed_at_startup` /
`cand_databases_changed_at_startup`, identical lists: Genomic + VDJbase); post
digests and top-up agreement are `true` because the crashed candidate startup had
already committed the same top-ups as the reference (section 4); MADC summary
match remains `false` only because the candidate side never booted to record one.

### Tooling fixes applied after the maintainer review (issue #112)

All three review findings are fixed in `compare_results.py` and
`probe_qtl_refbook.py`, each locked by a regression test in
`tests/unit/test_qtl_refbook_comparison_tooling.py` (8 tests, stdlib-only, run
offline against synthetic bundles):

1. **Unverified inputs can pass** — a verdict of PASS now additionally requires
   *established input identity*: pre-startup database digests present on both
   sides and equal across them. Missing or differing pre-startup digests force
   every scenario to UNVERIFIED, regardless of payload agreement.
2. **Scenarios can disappear** — the compared case list is taken from the single
   approved scenario table in `probe_qtl_refbook.APPROVED` (unioned with any ids
   recorded on either side), so even if both startups fail the comparison reports
   all 22 approved scenarios as UNVERIFIED instead of zero cases.
3. **Candidate mutations unrecorded** — a startup that fails is now recorded with
   post-startup database digests and `Sample.asc_genotype` presence before the
   error is returned, so the report can state what each side changed at startup
   (section 4 shows this working on the real crashing path).

Remaining release-readiness gaps, for maintainer review:

1. **SQLAlchemy 2.x startup regression in the tested candidate.** The current
   code now guards the missing `Allele` table (issue #109), but the historical
   candidate revision tested here remains unchanged.
2. **All 22 QTL/refbook scenarios remain unverified** until the comparison is
   repeated against a candidate containing the fix.
3. **Provenance discrepancy with the #47 candidate record** (section 4): needs
   maintainer awareness; affects how earlier "candidate boots" evidence should be
   read.
4. Out of scope and not verified here: QTL database rebuilds and Celery-driven
   reports (tested separately by the maintainer).

This document does not claim that the deployed environment has been verified by
Sandcastle; no deployment was touched, and all runs used disposable local copies
of approved public data against the live read-only MADC service.

## 6. Repeat commands

All paths below are absolute; run from any cwd. Each probe must start from a
freshly rebuilt static tree (startup mutates databases); verify digests before
and after.

```bash
REPO=/home/agent/workspace                 # repo root on this machine
WS=/home/agent/comparison-112              # disposable workspace
FIX=$REPO/tests/fixtures/release-comparison/qtl-refbook

# 0. Extract both revisions into separate trees (fresh, empty directories)
mkdir -p $WS/trees/ref-c258641 $WS/trees/cand-6d8528f
git -C $REPO archive c258641007d9542218213acccb4f8d4188e03c5c | tar -x -C $WS/trees/ref-c258641
git -C $REPO archive 6d8528fae27c8de3887d3221c880afb57af56fb1 | tar -x -C $WS/trees/cand-6d8528f

# 1. Manifest re-check inside each environment (exit 0 required)
/home/agent/miniconda/envs/digby_backend39/bin/python -I $FIX/manifest_check.py $WS/trees/ref-c258641/requirements.txt 109
$WS/envs/cand314/bin/python -I $FIX/manifest_check.py $WS/trees/cand-6d8528f/requirements-python3.14.txt 73

# 2. Rebuild each side's static tree from digest-verified copies (example for one side)
#    raw copies live in $WS/raw; approved digests are in section 2 and the fixture README.
mkdir -p $WS/runs/<side>/static/study_data/{VDJbase,Genomic}/db/Human/IGH \
         $WS/runs/<side>/static/study_data/{VDJbase,Genomic}/samples/Human/IGH \
         $WS/runs/<side>/static/study_data/QTL/db/Human/IGH \
         $WS/runs/<side>/static/study_data/QTL/dbsnp \
         $WS/runs/<side>/static/study_data/QTL/annotation
cp $WS/raw/airr-db.sqlite3     .../VDJbase/db/Human/IGH/db.sqlite3
cp $WS/raw/genomic-db.sqlite3  .../Genomic/db/Human/IGH/db.sqlite3
cp $WS/raw/qtl-extracted/db.sqlite3 .../QTL/db/Human/IGH/db.sqlite3
cp -r $WS/raw/qtl-aux/dbsnp/.   .../QTL/dbsnp/
cp -r $WS/raw/qtl-aux/annotation/. .../QTL/annotation/
sha256sum .../db.sqlite3   # must equal the approved values, section 2

# 3. Deterministic F6 ASC selection (records IGHD1-1 among 4 candidates)
/home/agent/miniconda/envs/digby_backend39/bin/python -I $FIX/select_f6_asc.py \
    $WS/raw/airr-db.sqlite3 $WS/raw/genomic-db.sqlite3

# 4. Probe each side (sequential: reference first, then candidate)
/home/agent/miniconda/envs/digby_backend39/bin/python -I $FIX/probe_qtl_refbook.py \
    --side ref --tree $WS/trees/ref-c258641 \
    --revision c258641007d9542218213acccb4f8d4188e03c5c \
    --static $WS/runs/ref/static --out $WS/evidence/ref
$WS/envs/cand314/bin/python -I $FIX/probe_qtl_refbook.py \
    --side cand --tree $WS/trees/cand-6d8528f \
    --revision 6d8528fae27c8de3887d3221c880afb57af56fb1 \
    --static $WS/runs/cand/static --out $WS/evidence/cand

# 5. Compare (exact-first; no tolerance) and emit markdown table
$WS/envs/cand314/bin/python -I $FIX/compare_results.py \
    --ref $WS/evidence/ref --cand $WS/evidence/cand \
    --out $WS/evidence/comparison.json --markdown $WS/evidence/comparison.md
```

Committed evidence (this repository, non-sensitive): the four scripts under
`tests/fixtures/release-comparison/qtl-refbook/`, plus
`tests/fixtures/release-comparison/evidence/qtl-refbook/{probe-ref.json,
probe-cand.json, comparison.json, comparison.md}` — statuses, expected statuses,
recorded facts, payload sha256s and digest provenance. Full payloads and startup
logs stayed in the disposable workspace; regenerate with the commands above.
