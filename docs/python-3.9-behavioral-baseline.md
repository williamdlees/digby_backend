# Python 3.9 behavioral baseline (issue #41)

**Historical record:** these measurements describe Python 3.9, not the current
Python 3.14 runtime or current test results. Commands and approval status below
reflect the original assessment. For current setup, coverage gates and release
validation, see [the testing README](../tests/README.md).

This document records the measurements and classifications that ticket 14 of
[the migration plan](python-3.14-migration.md) asks for: a scenario checklist per prioritized area,
an inventory of the disagreements those cases surfaced, the measured self-contained coverage with
its missed branches inspected, and the floating-point tolerances and coverage floors that remain to
be approved.

It approves nothing. Every approval checkpoint sits in its own table at the end, and no number here
is treated as a gate until a maintainer records the decision it belongs to. The machinery that
enforces approved decisions lives in [tests/gates.json](../tests/gates.json) and is described below;
what is recorded there today is evidence, not policy.

## What was measured, and how to reproduce it

One self-contained run of the unified runner, which isolates every suite in its own subprocess and
combines their coverage:

```console
python tests/run_tests.py            # or: node .sandcastle/run-command.mjs python tests/run_tests.py
```

The environment is the frozen one from [the Python 3.9 reference](python-3.9-reference.md) —
Python 3.9.25 in conda `digby_backend39`. The figures below were measured on this branch after
tickets #29–#40 landed, and they are the numbers recorded as pending proposals in the gate spec; a
fresh run that disagrees with them is the finding to resolve, not an error to silence.

Artifacts land in `tests/results/unit/`: `summary.json` (suite records plus the gate block),
`coverage.json` (the machine-readable measurement this document quotes), `coverage.xml`, and the
HTML report. Nothing is hidden from any of them — see [the testing README](../tests/README.md) for
what scope means.

## Measured baseline

| Measure | Value |
| --- | --- |
| Suites passed | 34 of 34, all self-contained |
| Tests run | 543, 0 skipped |
| Line coverage (overall) | **51.0%** (5034 / 9868 statements) |
| Branch coverage (overall) | **37.7%** (1572 / 4172 branches) |
| Partially covered branches | 348 |
| Line coverage (registered report code) | 55.3% (5034 / 9104 statements) |
| Branch coverage (registered report code) | 41.6% (1572 / 3780 branches) |

### The two denominators are not the same measurement

The registry-scoped figures count only the seven reports in
[api/reports/reports.json](../api/reports/reports.json) plus the shared helpers they exercise, which
is what [issue #40](https://github.com/williamdlees/digby_backend/issues/40) established. The nine
unregistered implementations (`allele_appearance`, `allele_support`, `allele_usage`,
`compare_datasets`, `gene_frequencies`, `haplo_heatmap`, `heterozygosity`, `rep_genotype`,
`rep_genotype_heatmap`) contribute 764 statements and 392 branches at zero measured coverage. The
gap between 51.0% and 55.3% is therefore a denominator change, not an increase in exercised
behavior — quoting either figure without the other would misread it as progress.

Approved gates are compared against the **overall** figures, never the scoped ones. Scoping is a
reporting rule over unchanged coverage; letting it decide a gate would mean that excluding a module
can raise the number a gate measures.

### Self-contained evidence only

This is one category: `unit`. No integration suite ran, since those need provisioned study data and
are initialized separately. Nothing here supports a claim about combined or deployment evidence,
and no integration floor exists in the gate spec — approving one now would make it pending by
definition rather than true. The representative datasets named in the migration plan's approval checkpoints
are not used anywhere in this measurement.

## Prioritized areas: scenario checklist

Each area below lists the cases considered *normal*, *relevant empty/invalid*, and
*decision-boundary*, together with the suites that exercise them and where those cases remain
pinned at reference behaviour rather than approved contracts. The checklists are proposed for
approval; approving them is the first checkpoint, and it unlocks the migration comparisons that
depend on accepted expected results.

### 1. Authentication (`api/system/system.py`, `api/restx.py`, JWT middleware)

| Class | Cases | Suites |
| --- | --- | --- |
| Normal | Issue access/refresh tokens and read them back through real requests; verify claimed identity and expiry handling | `test_system_auth` |
| Empty / invalid | Missing, malformed, expired or wrong-type token on each protected surface; a refresh against an already-consumed refresh token | `test_system_auth`, `test_open_api_validation` |
| Decision-boundary | Token lifetime boundaries; the approved contract for tokens that cannot authorize; unfixed baseline quirks recorded as reference behaviour rather than endorsed | `test_system_auth` (`InvalidRefreshTokenContractTests`) |

Measured: line 75.8%, branch **33.3%** over 66 statements, with `ConfigApi.get` never executed and
every loop/condition branch in it missed — `for wanted_slug in wanted_slugs:` (both the body and
the exit), `if r.status_code == 200:`, and the slug comparison loop inside the parsed response. The
suite exercises authentication through requests, so this module's *config-fetching* path has no
coverage at all; that is a gap to record rather than a case to invent around.

Open question for approval: whether `#72` (login credentials in the URL path) changes any of these
expected results. Until it is adjudicated, its cases stay pinned.

### 2. Sample and sequence filtering (`api/vdjbase/vdjbase.py`, `db/vdjbase_api_query_filters.py`)

| Class | Cases | Suites |
| --- | --- | --- |
| Normal | Individual and combined selectors returning the intended membership, hand-derived from each synthetic dataset | `test_vdjbase_sample_sequence_filters`, `test_download_reports` |
| Empty / invalid | Empty selector sets; selectors naming datasets, subjects or genes that do not exist | `test_vdjbase_sample_sequence_filters`, `test_sample_metadata_assembly` |
| Decision-boundary | Quirks where current behaviour looks like an existing ambiguity rather than a contract — 19 pinned cases across this suite, referencing #73/#74/#75 | `test_vdjbase_sample_sequence_filters` |

Measured: line 60.7%, branch 58.3% over 888 statements with 42 partial branches, and 20
never-executed functions in the two files combined. This is the largest area by statement count that
still has no approved expected results, so it carries the most disagreement into any migration
comparison.

### 3. Genotypes (`db/vdjbase_genotypes.py`, `api/reports/genotypes.py`)

| Class | Cases | Suites |
| --- | --- | --- |
| Normal | Allele and genotype assembly from a hand-derived synthetic dataset on both the repertoire and genomic paths; documented vs novel alleles; constant genes skipped | `test_vdjbase_genotype_computation`, `test_vdjbase_database_build` |
| Empty / invalid | Datasets with no genotype files; ambiguous-allele reference CSV absent or holding malformed rows | `test_vdjbase_genotype_computation` |
| Decision-boundary | Multiple asc/tigger genotype files for one sample; a deletion reported as both a deleted gene and an allele (#82); Windows path handling of `ds_dir` (#85) | `test_vdjbase_genotype_path_strip`, `test_vdjbase_genotype_computation` |

Measured: line 44.8%, branch **31.8%** over 572 statements with 39 partial branches and 6
never-executed functions (`process_asc_genotype`, `asc_name_to_vdjbase`, `new_allele`,
`add_compound_gene`, `create_merged_sequence`). Missed decision boundaries named explicitly in the
source: whether one or several asc files exist (L134–137), whether one or several tigger files exist
(L140), whether an ambiguous-allele CSV is present at all (L178), and the single-character `PATTERN`/
`ALLELES` zero-padding branches (L181–187). Those are the paths a Python 3.9 → 3.14 file-encoding or
path change would most plausibly alter, and they are currently untested.

### 4. API v1 metadata (`api_v1/open_api.py`)

| Class | Cases | Suites |
| --- | --- | --- |
| Normal | OpenAPI document generation; validation of a dataset against its schema | `test_open_api_validation`, `test_swagger_schema` |
| Empty / invalid | Payloads failing pydantic validation; lookups for unknown loci/genes against a provider map | `test_open_api_validation` |
| Decision-boundary | Schema metadata that must survive a SQLAlchemy version change unchanged | `test_swagger_schema` |

Measured: line 79.4%, branch 69.4% over 359 statements with 21 partial branches. The highest-coverage
area measured, and the one whose contract is most legible from its schema — but metadata changes
here are silent, so this area depends on exact structural comparisons rather than coverage numbers.

### 5. QTL / refbook results (`api/qtl/`, `api/refbook/`)

| Class | Cases | Suites |
| --- | --- | --- |
| Normal | Association results, usage, summary and pairing outputs against a hand-derived synthetic dataset | `test_qtl_results`, `test_refbook_results` |
| Empty / invalid | Empty result sets; dropped columns not being invented; datasets with no study | `test_qtl_results` |
| Decision-boundary | Seven pinned asymmetries in this area, each needing a maintainer decision (#33 referenced); whether a 1/3 usage may be published at all | `test_refbook_results`, `test_qtl_results` |

Measured: line 85.7%, branch 77.2% over 1260 statements — but the aggregate hides two modules at
essentially zero: `api/refbook/tree.py` (21.9% line, **0.0%** branch) and `sunburst.py` (23.7%,
**0.0%**), plus `db/qtl_maint.py` at 0% over 284 statements with 29 never-executed functions. Those
are the visualization builders most likely to break on a matplotlib or Pillow change, and they are
untested.

### 6. Affected database builders (`db/genomic_maint.py`, `db/genomic_ref.py`, `db/vdjbase_maint.py`)

| Class | Cases | Suites |
| --- | --- | --- |
| Normal | Build a genomic database and a vdjbase database end to end from synthetic study files | `test_genomic_database_build`, `test_vdjbase_database_build` |
| Empty / invalid | Missing or malformed input files; alleles whose gene cannot be resolved (#86 — now handled by skipping rather than aborting) | `test_genomic_database_build` |
| Decision-boundary | 51 partial branches across these files, concentrated in the maintenance and reference paths | both suites |

Measured: line 83.2%, branch 66.8% over 524 statements with no never-executed functions — the best
covered of the builder areas, which makes the remaining partial branches worth inspecting before any
schema change rather than after one.

### 7. Registered reports (`api/reports/` entry points and `report_utils.py`)

| Class | Cases | Suites |
| --- | --- | --- |
| Normal | Each registered report produces its documented output through a real request | `test_download_reports`, `test_novel_allele_support_reports`, `test_sequence_search_report`, `test_single_sample_reports` |
| Empty / invalid | Reports over datasets with no matching samples or variants; download paths rejecting invalid inputs | the same suites, plus `test_report_scope` for the registry contract |
| Decision-boundary | A plot archived twice inside the genotype directory (#98); the repertoire 'Sample info' export omitting the dataset column the genomic one declares (#100) | `test_download_reports` |

Measured: line 41.5%, branch **34.7%** over 1665 statements with 25 never-executed functions, driven
by the dispatcher `api/reports/reports.py` at 25.5% line and **6.5%** branch — it is only reached
through endpoints that these suites exercise partially. `report_utils.py`, shared by every report,
is at 84.2%/71.7%, which is why its changes propagate everywhere.

## Disagreements found while measuring

Criterion 2 asks for each disagreement to be classified before its case is treated as a migration
gate. Forty annotations across seven suites pin behaviour at reference level; four name an open
issue, and the rest are decisions no suite may invent for. None of them is approved here.

| Case | Classification | Issue | Gate status |
| --- | --- | --- | --- |
| Login credentials carried in the URL path | Pre-existing defect with a security consequence | [#72](https://github.com/williamdlees/digby_backend/issues/72) OPEN | Not a gate until adjudicated — the expected result it pins is what would change |
| A gene carrying `*Del` alongside another allele drops both from `deleted_genes` | Pre-existing ambiguous contract | [#82](https://github.com/williamdlees/digby_backend/issues/82) OPEN | Not a gate until adjudicated |
| Genotype paths stripped on Windows store absolute instead of dataset-relative paths | Pre-existing defect; code landed on this branch (`2f5cf6e`) but the issue is still open | [#85](https://github.com/williamdlees/digby_backend/issues/85) OPEN | Not a gate until closed — see `test_vdjbase_genotype_path_strip` |
| 'Sample files' export archives a plot inside the genotype directory twice | Pre-existing defect plus an ambiguity about whether zipfile's duplicate-name warning is a contract | [#98](https://github.com/williamdlees/digby_backend/issues/98) OPEN | Not a gate until adjudicated; pinned by `test_a_plot_inside_the_genotype_directory_is_archived_twice` |
| 'Sample info' export omits the dataset column that 'Genomic info' declares | Ambiguous contract about which report is right for a shared concept | [#100](https://github.com/williamdlees/digby_backend/issues/100) OPEN | Not a gate until adjudicated |
| Deletions double-reported by the repertoire path (deleted gene *and* `*Del` allele) | Pre-existing ambiguous contract | — | Pinned; needs a decision on which representation is authoritative |
| `/asc_seqs` drops deletion names on the AIRR-seq side only | Pre-existing asymmetry, not a defect either way | [#33](https://github.com/williamdlees/digby_backend/issues/33) area | Pinned by `AscSeqsTests.test_a_deletion_allele_is_dropped_on_the_airrseq_side_only` |
| `/asc_usage` splits `group_concat` lists on a literal comma, so sample names containing one mis-pair | Pre-existing defect with a data-integrity consequence | — | Pinned; needs a sanitising decision before floats round-trip changes under 3.14 |
| Whether a 1/3 usage may be published at all | Open scientific question, not a code question | — | `AscUsageTests.test_non_dyadic_fraction_is_not_pinned` records it explicitly |
| SQLite insertion order as output order | Not a contract; only dataset-level ordering is observable | — | Pinned where observable, never asserted otherwise |

The rule the suites already follow applies to all of them: a test may pin current behaviour and say
which classification it falls under, but may not invent a contract to make a migration comparison
pass. That is also why no tolerance exists for membership, allele/genotype selection or significance
flags — see below.

## Floating-point tolerances

Three suites use approximate comparisons; 13 call sites in total. Every one of them is recorded in
[tests/gates.json](../tests/gates.json) as **pending approval** with the justification it has today.
Approving a tolerance means recording that decision against the entry, not widening an existing one.

| Suite | Sites | What they relax | Recorded justification |
| --- | --- | --- | --- |
| `test_qtl_results` | 7 (L785, L792, L1048–1049, L1181, L1188, L1796) | p-values and their log transforms, reported usage/logit usage, omnibus p-values | Floats derived from log transforms of values the API emits; exact equality would compare representations rather than published results |
| `test_report_scope` | 2 (L171–172) | Scoped line/branch percentages | `coverage_metrics()` publishes these rounded to one decimal, so a full-precision fixture can differ only in that place; counts are asserted exactly elsewhere |
| `test_vdjbase_database_build` | 4 (L430, L458, L503, L543) | `max_kdiff` / `kdiff` carried into the database row | Decimal columns read back as decimals while fixtures were Python floats; matches the existing "DECIMAL round-trip tolerance" comment at L503 |

Discrete classifications stay exact. Membership sets, allele and genotype selection, significance
flags, and column names are compared with `assertEqual`/`assertIn`, and no entry in the gate spec
tolerates a change to them — so an unexpected float difference cannot quietly rewrite which alleles
are selected. [test_baseline_gate.py](../tests/unit/test_baseline_gate.py) enforces that inventory:
a suite using approximate comparisons must be declared, a declared suite must exist, and each entry
must carry a justification.

## Coverage floors and how they are enforced

`tests/gates.json` is the gate spec. Its shape is fixed by the loader (`GATE_SCHEMA_VERSION = 1`):
approved `unit` floors under `line_percent` and `branch_percent`, plus the tolerance inventory. A
foreign schema version, an unknown metric, a scope outside `('unit', 'all')`, an approved entry with
no approval reference, or a value outside `(0, 100]` is rejected at load time rather than enforced
half-way.

The runner reads it once measurement exists:

- **Approved** floors are compared against the measured overall percentages; any shortfall prints
  `GATE FAILED:` and makes the run exit non-zero. A partial floor (one metric unmeasured) is reported
  as pending rather than silently counted as met.
- **Unapproved** entries print `pending approval: unit line_percent awaits approval (proposed 51.0)`
  and change no exit code. That distinction is the point of the whole spec — a proposal that decides
  outcomes before review becomes policy by accident, and a floor nobody checks looks like protection
  while doing nothing. Both failure modes are pinned by tests.
- `summary.json` records the decision under `gates`: `scope`, `enforced`, `pending`, `failures`, plus
  whether measurement succeeded at all. "Enforced" and "pending" are kept separate so a summary can
  never be read as claiming coverage was checked when it was only reported.

To approve a floor, set its `value` to the percentage being enforced, set `"approved": true`, and put
the decision reference (issue or ticket) in `approval`. Do not reuse an entry that is still pending —
approve it by changing those three fields, or add the decision as a new issue and record both.

## Approval checkpoints (pending)

Nothing below is approved by this document. Each is evidence-dependent and blocks migration
comparison work:

| Checkpoint | What it needs | Status |
| --- | --- | --- |
| Scenario checklist approval | A decision that the per-area normal / empty-invalid / boundary cases above are the expected results, area by area | Pending — proposed here (ticket 14) |
| Disagreement adjudication | Decisions on #72, #82, #98, #100 and the pinned asymmetries, so their cases become gates rather than reference behaviour | Pending — not a gate until closed |
| Floating-point tolerance approval | A decision per inventory entry above; no tolerance is approved for migration comparisons yet | Pending — recorded as evidence only |
| Coverage floor approval | A chosen percentage per metric, then `"approved": true` with its decision reference in `tests/gates.json`; the measured baseline is the proposal's evidence, not an endorsement of 51.0%/37.7% | Pending — nothing enforced today |
| Missed-branch inspection before comparing | Decisions on whether the unexercised paths named above (config fetching, asc/tigger file handling, ambiguous-allele CSV, refbook tree/sunburst, `db/qtl_maint.py`) should gain tests before any runtime change | Pending — recorded here so they are not forgotten after a failure appears |
| Integration baseline | Measured integration coverage and its own floors once real study data is provisioned (#47 area); no integration gate exists in the spec | Pending — cannot be measured self-contained |

## Blockers for the next iteration

- Approving at least one floor and one tolerance converts this document from evidence into an
  enforced baseline; until then the runner enforces nothing it can enforce.
- The four issues named above must be adjudicated before their pinned cases can be used as migration
  gates, and #85 in particular has code landed on this branch while remaining open.
- No integration measurement exists, so no combined-evidence claim can be made from this baseline.
