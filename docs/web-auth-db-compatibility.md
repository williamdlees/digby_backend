# Web / authentication / database stack compatibility review

**Historical migration review:** versions, commands and pending decisions below
reflect the intermediate Python 3.9 assessment, not current runtime pins or
authentication behavior. See [the Python 3.14 runtime](python-3.14-runtime.md)
and [the testing README](../tests/README.md) for current guidance.

Ticket 16 of [the Python 3.14 migration plan](python-3.14-migration.md) ([issue #43](https://github.com/williamdlees/digby_backend/issues/43)) reviews the versions of the web, authentication and database stacks that must move together when the plan reaches Phase 3 step 2: a supported SQLAlchemy 2.x stack on Python 3.14. It records three things the plan asks for and nothing more:

- which pinned versions are mutually compatible today, and which pairs are tightly coupled enough that they cannot be upgraded independently;
- what was measured on an intermediate stack to validate authentication, public request contracts, database startup, queries, writes and commits against the accepted reference;
- every new warning the stack's own review flag names, with its call site, classified as adapted here, deferred to a group migration, or out of scope for this migration.

Like [the SQLAlchemy 1.4 transition record](sqlalchemy-1.4-transition.md), this is a record of measurements, not an approval. The review did not change dependency pins; its frozen reference stack is documented in [python-3.9-reference.md](python-3.9-reference.md). Where a version decision could not be made from evidence measured here, it is marked as pending rather than assumed.

## The environment this review was measured on

A fresh clone of the frozen reference environment, changed by exactly two distributions — the same bridge shape [ticket 15 recorded](sqlalchemy-1.4-transition.md), recreated for this ticket because its bridge environment is not present in this workspace:

| Role | Environment | Python | SQLAlchemy | sqlalchemy-filters |
| --- | --- | --- | --- | --- |
| Frozen reference (untouched) | `digby_backend39` | 3.9.25 | 1.3.19 | 0.12.0 |
| Intermediate stack (this review) | `digby_web_db_transition` | 3.9.25 | **1.4.54** | **0.13.0** |

A `pip list` diff between the two environments shows only those two distributions, plus `greenlet` — which SQLAlchemy 1.4 pulls in transitively and nothing else uses differently. That narrowness is what makes a suite failure on this stack evidence about SQLAlchemy and its API, not about everything that moved:

```bash
conda create -n digby_web_db_transition python=3.9 -y
/home/agent/miniconda/envs/digby_web_db_transition/bin/pip install -r requirements-test.txt
/home/agent/miniconda/envs/digby_web_db_transition/bin/pip install sqlalchemy==1.4.54 sqlalchemy-filters==0.13.0
```

`sqlalchemy-filters>=0.13` is not optional on this stack: [ticket 15 measured](sqlalchemy-1.4-transition.md) that the suite fails with `'Query' object has no attribute '_join_entities'` under filters 0.12 on SQLAlchemy 1.4, and that filters 0.13 alone does not break the frozen reference. The constraint is carried forward here because it is the first dependency coupling the final stack will inherit.

## Version review: what can move together, and what cannot

The review covers the versions [requirements.txt](../requirements.txt) pins today. "Compatible" below means *measured compatible on this intermediate stack* — the suites ran green on it — not an endorsement of any upgrade path, which is a maintainer decision at the Phase 3 approval checkpoints.

| Pair / group | Pinned today | Review finding |
| --- | --- | --- |
| Flask 2.1.2 + Werkzeug 2.2.3 + Jinja2 3.1.4 + flask-restx 1.0.3 | all four pinned together | Mutually compatible as pinned; all four run green on this stack. flask-restx is the oldest member of the pair: whether it can ride newer Flask/Werkzeug on Python 3.14, or must move alongside them, is the web group's first decision — none of these may be upgraded independently of the others in this repository's code, because every endpoint is declared through restx. |
| Flask-Security-Too 3.4.5 + WTForms 2.3.3 + Flask-WTF 1.0.1 + Flask-Login 0.6.2 + Flask-BabelEx | pinned together | Tightly coupled: the security extension imports `wtforms` directly in its form surface (`flask_security/forms.py`, `babel.py`, `unified_signin.py`), and Flask-BabelEx predates Python 3.9-era tooling. Authentication must be validated as a block against the baseline (`tests/unit/test_system_auth.py`, `test_open_api_validation.py`) — a partial move of any member changes the contract tests' inputs without changing their expected outputs, which would make the gate meaningless. |
| Flask-JWT-Extended 4.4.4 + PyJWT 2.8.0 | pinned together | Consistent pair on this stack; token handling exercised green in `test_system_auth.py`. |
| SQLAlchemy 1.3.19 → 1.4.54 (intermediate) → 2.x (final target) | reference pins 1.3.19 | The database group is one ladder, not three decisions: [ticket 15](sqlalchemy-1.4-transition.md) measured the 1.4 bridge, this ticket measured and adapted it, and the final 2.x selection at issue #45 inherits both. `sqlalchemy-filters` must move with SQLAlchemy (see above); Flask-SQLAlchemy 2.5.1 sits on the same rung — its own major upgrade is a database-group decision, not a web-group one. |
| Alembic 1.8.1 + Flask-Migrate 4.0.0 | pinned together | Migrations run against whatever SQLAlchemy is installed, so an Alembic major bump cannot precede the SQLAlchemy major bump it depends on. Deferred with the database group; no migration behavior was touched here. |
| Celery 5.2.7 (via `extensions.py`) + worker libraries | pinned | Background processing is a separate group in the plan and a separate ticket; nothing in this review measured it, and none of its pins were examined beyond confirming they import cleanly on this stack (`test_system_auth.py` and the app-loading suites exercise the wiring). |

What was deliberately *not* reviewed: numerical and model libraries (NumPy/SciPy/pandas and friends) belong to their own group ticket under Phase 3 step 4, and upgrading them here would have widened every failure mode this review needs to isolate.

## Adaptation made by this ticket

One file changed: [db/vdjbase_db.py](../db/vdjbase_db.py). Startup already used the portability-safe read shapes [ticket 15 chose](sqlalchemy-1.4-transition.md); what remained was transaction *boundaries*, which SQLAlchemy 1.4 names and 2.0 will enforce differently:

| Change | Why |
| --- | --- |
| Each `ALTER TABLE` top-up group now opens and ends its own transaction with `with ...connection.begin():` | DDL outside an explicit transaction runs on implicit autocommit, which 1.4 names as `RemovedIn20Warning` (b8d9) and 2.0 removes outright. One explicit transaction per database keeps today's all-or-nothing behaviour: a failed `ALTER` leaves the schema as it was found. |
| The redundant `session.commit()` calls after each DDL block were removed | `begin()` owns the commit once; leaving them changed nothing and kept a second, confusing end-of-transaction point in the code. |
| The startup `Details` read now ends its transaction explicitly: `session.commit()` on success, `session.rollback()` in the existing `except` | A session read leaves its implicit transaction open on both stacks. On 1.3 the following top-up `begin()` is refused by that open state in some paths; on 1.4 it nests a deprecated sub-transaction under it. Both shapes had to be measured out — see below. |

The failure branch is not defensive padding: the suite itself exercises it. A disposable tree missing the `details` table makes startup print `Error querying Details table for Human/IGH: ... no such table: details`, take the rollback path, and finish green — the same print existed before this change; what changed is that the failed read's transaction is now ended instead of left open.

### The two shapes that were tried and rejected

Per-stack defaults look similar and are not, which is why neither was trusted:

- **Wrapping the read itself in `provider.session.begin()`** fixed 1.4 but broke three tests on the frozen 1.3 reference with `A transaction is already begun` — 1.3 refuses to nest a session transaction over one already open from an implicit read, and does not allow ending it first without a commit/rollback pair.
- **Bare reads plus top-up `begin()`** (the pre-change shape) produced the opposite failure on 1.4: `Calling .begin() when a transaction is already begun, creating a 'sub' transaction` — deprecated nesting rather than an error.

The cross-version shape that survived measurement is the boring one: keep the read bare, end it with an explicit `commit()`/`rollback()` pair chosen per outcome, and let DDL own its own transaction. That is also the shape SQLAlchemy 2.0's `session.begin()` / `connection.begin()` story will want, which is why it was chosen over either version-specific trick.

## Scenario results

Both environments ran the full unit suite from the repository root, one after the other:

```bash
/home/agent/miniconda/envs/digby_backend39/bin/python tests/run_tests.py
SQLALCHEMY_WARN_20=1 /home/agent/miniconda/envs/digby_web_db_transition/bin/python tests/run_tests.py
```

| Measure | Frozen reference (SA 1.3) | Intermediate stack (SA 1.4, review flag on) |
| --- | --- | --- |
| Suites run | 23 | 23 |
| Tests run | 565 | 565 |
| Failures / errors | 0 / 0 | 0 / 0 |
| Skipped | 0 | 0 |

Which acceptance area each suite family stands for:

| Plan requirement | Suite(s) that carry it | Result on both stacks |
| --- | --- | --- |
| Authentication | `test_system_auth.py`, `test_open_api_validation.py`, `test_swagger_schema.py` | green; the auth/contract suites emitted **zero** warnings under the review flag, so no deprecated surface rides through them |
| Public request contracts | `test_open_api_validation.py`, `test_swagger_schema.py`, report contract tests | green, response shapes unchanged |
| Database startup | `test_disposable_databases.py` (incl. the quiet-reads guard and a new-interpreter startup test), `test_vdjbase_database_build.py`, `test_genomic_database_build.py` | green; startup reads + catalogue reads emit no `RemovedIn…` warning under `SQLALCHEMY_WARN_20=1` — that assertion is the executable form of this ticket's acceptance, and it also catches regressions if a later edit reintroduces a deprecated shape |
| Queries / writes / commits | `test_disposable_databases.py`, `test_vdjbase_sample_sequence_filters.py`, report/analysis suites over disposable trees | green; write-then-read round trips through committed sessions behave identically on both stacks |

`tests/unit/test_baseline_gate.py` ran and measured but did not enforce a coverage floor (floors pending approval, as [ticket 15 recorded](sqlalchemy-1.4-transition.md)); nothing in this ticket moved the gate.

## Warning and dependency-constraint review

Every unit suite was run once on the intermediate stack under `SQLALCHEMY_WARN_20=1` — SQLAlchemy 1.4's own flag for naming everything 2.0 will drop — with a custom `warnings.showwarning` recording each warning's message, category and resolved call site (the resolver overshoots onto adjacent lines for warnings raised through SQLAlchemy's deprecation wrappers; the message text identifies the feature and the source file narrows it). Totals below match the inventory exactly: 94 deprecation-class entries across 23 suites.

| Named feature | Count | Call sites measured | Classification |
| --- | --- | --- | --- |
| Implicit autocommit of DML (b8d9 family) | 20 | `tests/unit/test_vdjbases_stats.py:19,21` (19), `tests/unit/test_qtl_results.py:210` (1) | Test-harness legacy shapes. The startup paths this ticket adapted are now silent; these sites sit outside the guard's scope and belong to the database-group inventory below. |
| Legacy `Engine.execute()` | 19 | `tests/unit/test_vdjbases_stats.py:19,21` | Same classification as above — one test file, raw `engine.execute()` strings inside a loop. |
| Passing a string to `Connection.execute()` | 19 | `tests/unit/test_vdjbases_stats.py:19,21` | Same classification. (The app-side string shapes were wrapped in `text(...)` by [ticket 15](sqlalchemy-1.4-transition.md) and remain clean.) |
| Implicit `ORDER BY` from `DISTINCT` | 13 | `api/vdjbase/vdjbase.py:641` | Deferred to the database-group query migration (issue #47): rewriting it changes which row wins on ties, so it is coordinated work, not a mechanical port. |
| Legacy `select([columns])` calling style | 8 | `api/qtl/qtl.py:311` (5), `tests/unit/test_disposable_databases.py:220,236` (3) | The app site is deferred with the legacy-Query inventory; the two test sites are deliberate legacy-shape coverage for the disposable-DB fixtures and stay. |
| `SelectBase.as_scalar()` deprecated | 5 | `api/qtl/qtl.py:311` | Same deferred site as the row above — one expression, one decision, when the database group migrates queries. |
| Sequence-style `whens` to `case()` | 3 | `api/qtl/pairing.py:121` | Deferred to the database-group query migration. |
| `Query.get()` legacy | 2 | `tests/unit/test_vdjbase_database_build.py:484,486` | Test-harness only; no app-side use measured. |
| Legacy `Connection.connect()` | 1 | message identifies it; app-side call is `ContentProvider.__init__` in [db/vdjbase_db.py](../db/vdjbase_db.py) (`self.db.connect()`) | App-level connection shape, deferred: the provider deliberately holds one long-lived engine connection and binds sessions to it (see `get_session`/`close_session`). Re-shaping it is a database-group decision that touches every `ContentProvider` caller; the quiet-reads guard passes around it because it asserts on `RemovedIn…`-prefixed warnings only, and this shape is named by the review flag as legacy rather than removal-class. |
| `.close()` on a branched connection | 1 | session/connection teardown of providers bound to explicitly acquired connections ([db/vdjbase_db.py](../db/vdjbase_db.py) close paths) | Same decision point as the row above. Two maintenance scripts (`db/genomic_maint.py`, `db/vdjbase_maint.py`) hold the same `engine.connect()` shape but were not exercised by the unit suites, so no count is measured for them; recorded here as latent rather than clean. |
| `declarative_base()` moved to `sqlalchemy.orm.declarative_base` | 3 | `db/vdjbase_model.py:8`, `db/genomic_db.py:6`, `db/qtl_model.py:28` | `MovedIn20Warning` — a relocation, not a removal. One entry each because modules are imported once per process; every model module carries it into the database-group migration at issue #45. |

Counted but deliberately not classified as migration scope, because criterion 3 keeps intentional contract/scientific behaviour out of this migration and none of these is a deprecation:

| Noise class | Count | Why it is out |
| --- | --- | --- |
| `SAWarning`: sqlite dialect does not support `Decimal` natively | 215 | A data-layer coercion question for the model/numerics group, present on every stack measured; converting stored types would change scientific values. |
| `SAWarning`: cartesian product between FROM elements | 20 | Query-construction quality in the database group's inventory, not a removal warning. |
| `BiopythonWarning`: partial codon | 6 | Scientific/data question owned by report pipelines; pre-existing on both stacks. |
| `ResourceWarning`: unclosed files in fixtures | 76 | Test-fixture hygiene across disposable-DB suites; a separate small cleanup, not dependency compatibility. |

Dependency constraints carried forward: `sqlalchemy-filters>=0.13` is required once SQLAlchemy moves to 1.4+ (measured by ticket 15, re-confirmed by the environment diff above); the final stack's supported Python version and the exact web/auth set are issue #45's decision, and this review's findings are its input, not its output.

## What remains unverified

- The final SQLAlchemy 2.x stack on Python 3.14 — no such environment exists in this workspace, so nothing here speaks for it beyond the shapes chosen to survive both intermediates.
- Integration and deployment scenarios: real study data, deployed services, worker behaviour, Windows. The plan's escape hatch applies — if intermediate stacks cannot remain green, coordinated work stays on a migration integration branch until complete runtime verification; this ticket's branch carried that role and its suite runs are green on both stacks.
- The numerical/model and background-processing groups, which no measurement here touched.

## Approval checkpoints (pending)

- Issue #45: the final SQLAlchemy revision, the Python 3.14 supported set, and whether `ContentProvider`'s long-lived-connection shape survives into 2.x or is re-shaped with it.
- The web/auth group ticket: confirm the flask-restx / Flask-Security-Too / WTForms block decision against the authentication baseline before moving any member.
- Whether the deferred inventories above (legacy `session.query()` shapes, `select([...])`, `DISTINCT`/`ORDER BY`, `as_scalar`, `case(whens)`) are accepted as the database-group migration scope in issue #47, sized as measured rather than by impression.
