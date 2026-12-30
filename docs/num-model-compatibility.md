# Numerical and model library compatibility review

**Historical migration review:** versions, commands and pending decisions below
reflect the intermediate Python 3.9 assessment, not current runtime pins or setup.
See [the Python 3.14 runtime](python-3.14-runtime.md) and
[the testing README](../tests/README.md) for current guidance.

Ticket 17 of [the Python 3.14 migration plan](python-3.14-migration.md) ([issue #44](https://github.com/williamdlees/digby_backend/issues/44)) reviews the numerical and model dependencies pinned today when the plan reaches Phase 3 step 4: the group upgrade of NumPy/pandas/SciPy/Biopython/lxml/receptor-utils/xlwt. It records what the plan asks for and nothing more:

- which of those pins can move together to Python 3.14-supported versions, and which pairs are coupled tightly enough that they cannot be moved independently;
- what was measured on an intermediate stack to validate metadata, filtering, genotype, QTL, builder and registered-report scenarios against the accepted reference;
- every deprecation-class warning observed under review flags — classified as originating from an upgraded library (none were), adapted here (none needed), pre-existing and deferred to a group migration (two), or out of scope — plus the dependency constraints that no measurement here could settle.

Like [the web/auth/database compatibility review](web-auth-db-compatibility.md) before it, this records measurements, not an approval. The review did not change runtime pins; the final selection was made separately in issue #45.

## The environments this review was measured on

A fresh clone of the frozen reference environment, changed by exactly three distributions:

| Role | Environment | Python | numpy | pandas | receptor_utils | scipy / biopython / lxml / xlwt / plotly |
| --- | --- | --- | --- | --- | --- | --- |
| Frozen reference (untouched) | `digby_backend39` | 3.9.25 | 1.23.5 | 1.5.1 | 0.0.67 | pinned as today |
| Intermediate stack (this review) | `digby_num_model_transition` | 3.9.25 | **2.0.2** | **2.3.3** | **0.0.69** | pinned as today |

A full `pip list` diff between the two environments shows only those three distributions, plus `tzdata 2026.6`, which no package in either environment declares a dependency on and no application code references — an install artifact of this ticket's environment creation, not part of the upgrade set. That narrowness is what makes any suite failure on this stack evidence about numpy/pandas/receptor-utils specifically:

```bash
conda create -n digby_num_model_transition python=3.9 -y
/home/agent/miniconda/envs/digby_num_model_transition/bin/pip install -r requirements-test.txt
/home/agent/miniconda/envs/digby_num_model_transition/bin/pip install numpy==2.0.2 pandas==2.3.3 receptor-utils==0.0.69
```

numpy stopped at 2.0.2 because that is the highest release installable on Python 3.9 (numpy ≥2.1 requires Python ≥3.10); scipy and biopython stayed pinned for the same reason — their next supported releases require Python ≥3.10. A separate isolated environment therefore measured those libraries at Python-3.14-supported versions directly; see below.

### The isolated Python 3.14 library environment

uv-managed CPython **3.14.10** carrying only the numerical/model group — no web, authentication or database stack, so nothing in it speaks for application behavior:

| Library | Version installed | Pattern checks passed |
| --- | --- | --- |
| numpy | 2.6.0 | yes |
| scipy | 1.18.1 | yes |
| lxml | 6.2.1 | yes |
| xlwt | 1.3.0 | yes |
| receptor-utils | 0.0.69 | yes (`sequence_alignment.create_alignment`, `simple_bio_seq` CSV round trip) |
| biopython | 1.89 → **1.88** (bisection, see below) | yes at 1.88; `Align.PairwiseAligner` verified separately at 1.89 |

Each check mirrors a call site in the repository rather than a library test suite: `_matrix`/`_extent` byte-stack and boolean-mask logic (`api/refbook/tree.py`), `_box` quantiles (`api/qtl/pairing.py`) and `gapped_distances` broadcasting (`api/refbook/tree.py`), `hierarchy.linkage(squareform(...))` + `leaves_list` (`api/refbook/tree.py`), `Bio.Align.PairwiseAligner.align/score` (`api/refbook/tree.py`), `create_alignment(sequences, sequence_type=..., codon_wrap=...)` (`api/refbook/refbook.py:612`), `simple_bio_seq.read_csv/write_csv` round trip (`db/vdjbase_genotypes.py:512`, `api/reports/*`), `lxml.html.fromstring` + xpath (`db/imgt_assembly.py`), and `xlwt.Workbook` save (`api/reports/allele_appearance.py`). Result: **8/8 passed on Python 3.14**, including biopython 1.89's own aligner — so biopython the library moves fine; what breaks is receptor-utils' internal import of it, below.

## Version review: what can move together, and what cannot

"Compatible" below means *measured or pattern-verified as described*, not an endorsement of a final selection, which is issue #45's decision at the Phase 3 approval checkpoints.

| Pin today | Measured cp314 floor / path | Review finding |
| --- | --- | --- |
| numpy 1.23.5 | first cp314 release: **2.3.2** (measured from PyPI wheel tags) | Repo usage is a small API-stable surface, covered by the pattern checks listed in "The isolated Python 3.14 library environment" above: `np.frombuffer`, `np.stack` over uint8, boolean masks with `argmax`/`where`/`.any()`, `np.quantile` over an explicit `[0.25, 0.5, 0.75]` list (`api/qtl/pairing.py:_box`), broadcast comparisons in `gapped_distances`, and the plain helpers `np.asarray`, `np.arange`, `np.maximum`, `np.minimum`, `np.abs`, `np.unique`, `np.zeros`. All of those call shapes were exercised green at numpy 2.0.2 on Python 3.9 and re-checked as patterns under numpy 2.6.0 on Python 3.14. Nothing in this repository uses the numpy-2 removals (`np.float`, scalar aliases), so any release ≥2.3.2 should be selection-safe; the measurement gap between 2.0.2 and the floor is recorded, not papered over. |
| pandas 1.5.1 | first cp314 release in the 2.x line: **2.3.3**; the 3.x line starts at 3.0.0 | Measured fully green on this stack at 2.3.3, including every TSV read/write round trip (`api/reports/report_utils.py` `check_tab_file`, `db/vdjbase_genotypes.py`). Grep found no pandas-3-excluded API under `api/`/`db/`: no `DataFrame.append`, positional-axis `concat`, merge or Excel IO. The single `inplace=` occurrence (`DataFrame.sort_values` at `api/reports/rep_genotype_heatmap.py:97`) is not exclusionary — a pattern probe on pandas 3.0.6 under CPython 3.14 ran that exact call shape green and silently accepted it, raising no deprecation warning — but the module it lives in is an unregistered implementation (`api/reports/reports.json` does not name it) exercised by no unit suite, so it is latent rather than measured for a 3.x jump, like `db/imgt_assembly.py` above. Whether the final stack rides 2.3.3 or jumps to 3.x therefore stays #45's call; 3.x was deliberately not measured here because no Python 3.9 environment can run it and an uncoordinated jump would muddy this review's attribution. |
| scipy 1.13.1 | first cp314 release: **1.16.1** | Cannot move on Python 3.9 (newer releases require ≥3.10). Usage is one call graph — `scipy.cluster.hierarchy.linkage`/`squareform`/`leaves_list` in `api/refbook/tree.py` — stable from scipy 1.8 through the installed 1.18.1 pattern check on Python 3.14. |
| biopython 1.85 | first cp314 release: **≥1.86** (py ≥3.10 required) | **Coupled constraint, measured by bisection:** receptor-utils 0.0.69 imports `from Bio.Align import MultipleSeqAlignment, AlignInfo` in `simple_bio_seq`; `AlignInfo` is gone from the top-level `Bio.Align` export in **biopython 1.89** (no `Bio.Align.AlignInfo` submodule either, and no `SummaryInfo` class anywhere in the package). Versions ≤1.88 import fine; 1.89 fails at receptor-utils import — which is an *app startup* failure, not a test-only one, because `simple_bio_seq` is imported from `db/vdjbase_genotypes.py`, `db/genomic_ref.py`, `db/build_gff.py` and the report modules. If #45 wants biopython ≥1.89 it must also shim `AlignInfo`, vendor it, or wait for a receptor-utils release that stops importing it. |
| lxml 5.2.2 | latest (6.2.1) ships cp39 wheels, so this pin could move even on Python 3.9; first cp314-era floor **≥6.1.1** | The only consumer is `db/imgt_assembly.py`, which no unit suite exercises (it fetches live IMGT pages and writes through `requests`). Not a blocker for any of the floors above, but it is latent: a future lxml bump must be validated by hand or via a new integration scenario. |
| receptor_utils 0.0.67 → **0.0.69** | pure `py3-none-any` wheel — no cp floor at all | Measured green across every suite that touches it (refbook alignment rendering, genotype CSV import, report writers). The diff is mostly additive, with two repo-reachable edits worth stating precisely rather than glossed as "improved". 0.0.68 extended `sequence_alignment.create_alignment` to accept C-sequence inputs alongside V/D/J (`api/refbook/refbook.py:612` renders alignments through it; covered by the refbook suite). 0.0.69 also changed `number_v.check_conserved_residues`, which no module calls directly but which is reached transitively: `gap_sequence` calls it, `db/genomic_ref.py:71` calls `gap_sequence` while deciding an allele's functionality from its notes (`'Stop' in notes` -> `Pseudogene`, otherwise `ORF`), and `test_genomic_database_build` exercises that path end to end. The truncation edit (early return -> appended note) is behaviour-preserving here because the suite pins `'truncated' in v_allele.notes`; the stop-codon boundary shift (`pos <= 103` -> `pos < 103`) and the new length guards are pinned by no assertion, so an allele carrying a stop codon at translated index exactly 103 could move from `Pseudogene` to `ORF` — recorded as an open risk in issue #105 rather than absorbed into "green". |
| xlwt 1.3.0 | latest release; pure Python, no wheels at all | Zero risk observed: one workbook builder (`api/reports/allele_appearance.py`) exercised green here and in the Python 3.14 pattern check. |
| plotly 5.23.0 | — | Dead pin on the Python side: `grep` finds zero Python imports anywhere in the repository; it exists only for the R scripts under `api/reports/R_scripts/`. Removal is a separate, non-migration cleanup and was not bundled into this ticket. |

## Adaptation made by this ticket

**None.** The group moved on all four measured axes — numpy 1.23.5→2.0.2, pandas 1.5.1→2.3.3, receptor_utils 0.0.67→0.0.69 — with zero application source changes and zero test failures on either stack. That is the outcome Phase 3 step 4 asked to confirm before widening: the existing call shapes are cross-version safe for this group, so #45's final pin selection inherits no code debt from it.

The pattern review that made "none" credible: every pandas consumer goes through `read_csv(sep='\t')` / `to_csv(sep='\t', ...)` TSV round trips with explicit or inferred dtype (`api/reports/report_utils.py`, `db/vdjbase_genotypes.py`, report writers); the numpy consumers are the API-stable surface listed in "The isolated Python 3.14 library environment" above; receptor-utils is imported as whole modules, never by attribute probing. No positional-axis `concat`, no removed numpy aliases and no Excel IO under `api/`/`db/` — verified by grep before measurement and re-verified after the green run; the one `inplace=` occurrence is handled in the pandas row above.

## Scenario results

Both environments ran the full unit suite from the repository root:

```bash
/home/agent/miniconda/envs/digby_backend39/bin/python tests/run_tests.py
/home/agent/miniconda/envs/digby_num_model_transition/bin/python tests/run_tests.py
```

| Measure | Frozen reference | Intermediate stack (this review) |
| --- | --- | --- |
| Suites run | 23 | 23 |
| Tests run | 565 | **565** |
| Failures / errors | 0 / 0 | **0 / 0** |
| Skipped | 0 | **0** |

Which acceptance area each suite family stands for (the plan's scenario list for this group):

| Plan requirement | Suite(s) that carry it | Result on both stacks |
| --- | --- | --- |
| Metadata | `test_open_api_validation.py`, `test_swagger_schema.py`, `test_sample_metadata_assembly.py` | green; response shapes unchanged |
| Filtering | `test_vdjbase_sample_sequence_filters.py`, `test_download_reports.py` | green; filter semantics and report files identical |
| Genotypes | `test_vdjbase_genotype_computation.py`, `test_vdjbase_database_build.py`, `test_vdjbase_genotype_path_strip.py` | green; every kdiff/DECIMAL comparison inside the existing pending tolerance unchanged |
| QTL / refbook | `test_qtl_results.py`, `test_refbook_results.py`, `test_qtl_project_links.py` | green; p-values and their log transforms still compare inside the pending float tolerance, discrete significance flags still exact |
| Builders | `test_genomic_database_build.py`, `test_vdjbase_database_build.py` | green; end-to-end synthetic builds produce identical databases |
| Registered reports | `test_download_reports.py`, `test_single_sample_reports.py`, `test_sequence_search_report.py`, `test_novel_allele_support_reports.py`, `test_report_scope.py` | green; file contracts and coverage metrics unchanged |

`tests/gates.json` floors were measured but not enforced (the proposed line-coverage floor of 51.0% and branch-coverage floor of 37.7%, both `approved: false`, are pending approval — the same proposal as on the frozen reference, so this group introduced no coverage movement). No new approximate comparison was added to the gate spec, and none was needed: every numerical difference that mattered stayed inside an existing approved-or-pending tolerance entry.

## Warning and dependency-constraint review

Census method: full unit suite re-run on the intermediate stack with
`PYTHONWARNINGS=always::FutureWarning,always::DeprecationWarning` exported
(`tests/run_tests.py` launches each suite as a subprocess with inherited stdio,
so suite-level warnings surface in the same stream). The three heaviest pandas
consumers — `test_vdjbase_database_build`, `test_qtl_results`,
`test_genomic_database_build` — were additionally run with `UserWarning`
included in the filter.

Two entries surfaced under flags; both were then re-tested on the frozen
reference under the identical flag settings to decide whether they originate
from the upgraded libraries or are pre-existing:

| Entry | Source measured | Classification |
| --- | --- | --- |
| `DeprecationWarning`: jsonschema `RefResolver` deprecated as of v4.18.0, raised at `flask_restx/api.py:23` | Fires on `import flask_restx.api` identically in both environments; the `jsonschema` version is identical across the two environments (full `pip list` diff) | Web-group concern, not numerical — part of the flask-restx/jsonschema block issue #43's review deferred. Out of scope here; deferred with that group. |
| `BiopythonDeprecationWarning`: `Bio.pairwise2` deprecated | Emitted while running `test_sequence_search_report` identically in both environments (biopython is pinned identically there); the only consumer is `api/reports/sequence_search.py:14,122,143,150` | Pre-existing deprecation. Moving the sequence-search report off `pairwise2` would change alignment scores — a scientific classification decision that acceptance criterion 4 keeps separate from dependency movement — so it cannot be folded into a biopython floor bump; deferred alongside biopython itself in issue #45. |

Neither entry originates from numpy, pandas or receptor-utils: across all 23
suites the three upgraded libraries emitted zero deprecation-class entries, and
the heavy trio above emitted none in any category. There is therefore nothing
for this ticket to adapt, block or defer at library level; what it records are
the two pre-existing entries above so issue #45 inherits them sized and
classified rather than rediscovering them. The pre-existing noise classes #43
counted (Biopython partial-codon `UserWarning`s from report pipelines, sqlite
`Decimal` coercion warnings) were not re-counted by this census and remain
theirs to classify — none originates in a dependency moved here.

Constraints carried forward instead of warnings:

- **receptor-utils ≤ biopython 1.88** while receptor_utils stays at 0.0.69 (measured bisection above).
- **numpy ≥2.3.2, scipy ≥1.16.1, biopython ≥1.86, lxml ≥6.1.1** as the first Python 3.14-supported release of each — floors recorded from PyPI wheel metadata, not assumed.
- **pandas:** choose 2.3.3 (measured here, only cp314-capable 2.x line) or take the deliberate jump to 3.x with a full-stack validation run under #45; no repo pattern excludes either.
- **numpy and scipy must move as a pair**: today's pinned `scipy==1.13.1` declares `Requires-Dist: numpy<2.3,>=1.22.4`, so a numpy selection above the recorded 2.3.2 floor cannot coexist with that scipy pin. On Python 3.9 this is why numpy stopped at 2.0.2; at #45's selection it becomes an install-time constraint rather than an assumption.

## What remains unverified

- pandas 3.x and any numpy / scipy / biopython release above the recorded floors (≥2.3.2, ≥1.16.1, ≥1.86) behavior on this repository's code — no Python 3.9 environment can host them, so their evidence is the recorded floors plus the pattern review above, not a suite run. The one pattern-level pandas-3 probe made during this review is recorded in the pandas row; it was never a full-suite run.
- The coordinated final stack on Python 3.14 including web/auth/database and background processing: nothing here speaks for it; issue #45 owns that environment.
- `db/imgt_assembly.py`'s lxml path (latent, unexercised by any suite) against whatever lxml lands.
- Deployment, worker and Windows behavior — out of scope for a dependency-group measurement ticket, as the plan's escape hatch already anticipated.
- Until issue #45 builds the coordinated Python 3.14 environment, these intermediate-stack measurements are this group's only runtime evidence; if that build forces any pin off the floors or paths recorded above, it re-runs under those constraints rather than silently absorbing them.

## Approval checkpoints (pending)

- Issue #45: final numpy / pandas / scipy / biopython / lxml selections against the floors recorded above, including the pandas 2.3.3-vs-3.x decision and the biopython ≤1.88 constraint (or its shim/vendor path).
- Whether receptor-utils should be re-pinned once a release stops importing `Bio.Align.AlignInfo`; until then its ceiling is fixed by biopython, not by preference.
- Approval of the gates.json tolerance inventory (`test_qtl_results`, `test_report_scope`, `test_vdjbase_database_build`) as it stands — this ticket measured under it and added nothing to it.
