# SQLAlchemy 1.4 transition bridge

**Historical migration review:** the temporary Python 3.9 environments, commands
and pending decisions below are not current setup guidance. See
[the Python 3.14 runtime](python-3.14-runtime.md) and
[the testing README](../tests/README.md) for current guidance.

Ticket 15 of [the Python 3.14 migration plan](python-3.14-migration.md) builds a temporary
environment whose only job is to make deprecated database APIs visible while they still run, so that
the final SQLAlchemy 2.x stack in [ticket 16](https://github.com/williamdlees/digby_backend/issues/43)
has fewer surprises waiting for it. This document records the bridge, what was measured on it, and
what was deliberately left alone.

Like [the frozen reference](python-3.9-reference.md), this is a record of measurements, not an
approval: nothing below has been signed off by a maintainer, and no dependency pin in this repository
was changed to make any of it happen. A figure that could not be measured is stated as unverified.

## What the bridge environment is, and what it is not

| Role | Environment | Python | SQLAlchemy | sqlalchemy-filters |
| --- | --- | --- | --- | --- |
| Frozen reference (untouched) | `digby_backend39` | 3.9.25 | 1.3.19 | 0.12.0 |
| Transition bridge (this ticket) | `digby_sa14_transition` | 3.9.25 | **1.4.54** | **0.13.0** |
| Neutrality check for filters | `digby_sa13_f013` | 3.9.25 | 1.3.19 | **0.13.0** |

The bridge differs from the frozen reference by exactly two distributions, and every other package
is at the same version in both — verified with `python -m pip list` in each environment rather than
assumed. That narrowness matters: a suite failure on the bridge is therefore evidence about
SQLAlchemy and filters, not about everything else that happened to move.

Neither environment is a deployment target. The plan's Phase 3 explicitly says SQLAlchemy 2.x for
Python 3.14 is where this ends, and the intermediate version is not an additional permanent runtime.
At the time, the runtime manifest pinned `SQLAlchemy==1.3.19` and `sqlalchemy-filters==0.12.0`;
[the frozen reference](python-3.9-reference.md) documents those historical pins.

### Creating the environments

The three environments live outside the repository (`/home/agent/miniconda/envs` on this machine), so
reproducing them changes no tracked file:

```bash
conda create -n digby_sa14_transition python=3.9 -y
/home/agent/miniconda/envs/digby_sa14_transition/bin/pip install -r requirements-test.txt
/home/agent/miniconda/envs/digby_sa14_transition/bin/pip install sqlalchemy==1.4.54 sqlalchemy-filters==0.13.0

conda create -n digby_sa13_f013 python=3.9 -y
/home/agent/miniconda/envs/digby_sa13_f013/bin/pip install -r requirements-test.txt
/home/agent/miniconda/envs/digby_sa13_f013/bin/pip install sqlalchemy-filters==0.13.0
```

On Windows, use `%USERPROFILE%\miniconda\envs\<name>\Scripts\python` as above (the reference doc
uses `.venv-reference-39` for its own reproduction; these are conda environments because the frozen
reference was measured in one and a like-for-like comparison is worth more than a convenient name).

## Why `sqlalchemy-filters` had to move alongside SQLAlchemy

The bridge is not just "SQLAlchemy 1.4, everything else equal" — filters have to follow it or the
suite stops meaning anything:

| Stack | Outcome |
| --- | --- |
| SA 1.3 + filters 0.12 (frozen reference) | Full unit suite green. |
| SA 1.4 + filters 0.12 | `test_download_reports` errored in 24 cases; `test_vdjbase_sample_sequence_filters` errored in 32, all with `'Query' object has no attribute '_join_entities'`. |
| SA 1.4 + filters 0.13 (bridge) | Full unit suite green. |
| SA 1.3 + filters 0.13 (`digby_sa13_f013`) | Full unit suite green — exit 0, same per-suite case counts as the frozen reference. |

The third row is the bridge; the fourth is the one that makes the first two rows comparable. Because
filters 0.13 runs identically on SA 1.3, moving it in isolation off the frozen reference would have
introduced a second uncontrolled variable at the same time as SQLAlchemy moved, and any resulting
failure could not be attributed to either change. Measuring that row is why the bridge's evidence is
attributed to two specific distributions rather than "the upgrade".

A consequence worth recording for ticket 16: filters >= 0.13 is a *prerequisite* of SQLAlchemy 1.4+,
not an optional upgrade, and filters 0.12 on this codebase is not neutral with respect to that stack.
Whether the frozen reference should be refrozen at filters 0.13 is a maintainer decision, made before
the reference environment moves.

## Adaptations made by this ticket

Three call sites reached for APIs whose behavior differs between the two stacks. Each was changed to
the narrowest shape that runs on both without changing what reaches the database.

| File | Change | Reason |
| --- | --- | --- |
| [db/vdjbase_db.py](../db/vdjbase_db.py) | Startup `created_on` read now uses `Details.__table__.select()` and `.fetchone()`. | The previous ORM-level read only worked on 1.3; see the regression below. |
| [db/vdjbase_db.py](../db/vdjbase_db.py) | Both `ALTER TABLE` statements wrapped in `text(...)`. | Raw SQL strings reaching `execute()` are deprecated under SQLAlchemy 2.0; wrapping says so explicitly and adds no behavior change. |
| [api/qtl/qtl.py](../api/qtl/qtl.py) | The two plain reads in `_describe` wrapped in `text(...)`. | Same reason. Neither needs a mapper, so there is nothing to gain by routing through one. |

The result shapes were preserved rather than substituted, and that choice was measured, not assumed:
a datetime column has to come back as a datetime because callers treat it as one.

### The regression the bridge exposed — a production startup path that had silently stopped working

The startup `created_on` read is wrapped in `except Exception` and only prints on failure, so nothing
in the test suite could see it break. Measured over an identical disposable tree:

- Frozen reference (`digby_backend39`): `Error querying…` absent, and the provider reports
  `CREATED=datetime.datetime(2019, 4, 17, 8, 30, 15)`.
- Bridge (`digby_sa14_transition`): prints `InvalidRequestError: When initializing mapper mapped class Allele->allele, expression 'Sample' failed to locate a name ('Sample')`, then `CREATED=None`.

The exception is swallowed by the existing handler, so on SQLAlchemy 1.4 every database in the tree
loses its creation date at startup and no test fails. That is exactly the kind of finding this ticket
exists to surface: it is not a new bug introduced here, it is an API-shape difference that would have
become a silent data-visibility change under SQLAlchemy 2.x if left unexamined.

Why `Sample` in particular: at startup no API module has been imported yet, so the AIRR models'
mapper registry is incomplete and any mapper-bound expression fails to resolve relationship names
before it can reach the row. Importing `db.vdjbase_airr_model` early was considered and rejected —
that module shares the same `Base.metadata`, so importing it at startup would register MiAIRR tables
in a shared metadata set, and `db/vdjbase_maint.py:52` plus test fixtures that call `create_all` over
that metadata would then materialize them.

The first fix attempted here was `text('select created_on from details limit 1')`. It runs on both
stacks and it broke a public contract: SQLite hands back the stored string, so `created` became
`'2019-04-17 08:30:15'` instead of a datetime. That fails [api/genomic/genomic.py](../api/genomic/genomic.py)
and [api/vdjbase/vdjbase.py](../api/vdjbase/vdjbase.py), which call `.strftime('%Y-%m-%d')` on what
startup set, and it changes the shape of any aggregation over creation dates. The table read keeps the
type: the value comes through that column's own type binding, so callers still get a datetime.

### Read-shape portability matrix

Every row below was executed against both stacks with `SQLALCHEMY_WARN_20=1` set on the bridge, and
is recorded here because choosing a shape by preference is easy to do badly:

| Shape | SA 1.3 | SA 1.4 | Note |
| --- | --- | --- | --- |
| Bare string into `session.execute()` | Runs, with `RemovedIn20Warning` under the review flag | Runs, same warning | Rejected for the two adapted reads: the warning names it in the review pass this ticket exists to perform. |
| `text('select …')` | Runs, no warnings | Runs, no warnings | Chosen where only raw SQL is needed. |
| `select([column]).fetchall()` | Runs | Runs once mappers resolve, but deprecated (`RemovedIn20Warning: The legacy calling style of select()`) | Rejected as the startup fix: it works on both stacks while being itself on the removal list. |
| Bare `select(column)` | `NotImplementedError: Operator 'getitem' is not supported on this expression` | Runs | Unportable across this bridge; only the final 2.x stack will want this shape. |
| `Details.__table__.select()` + `.fetchone()` | Runs, returns a datetime | Runs, returns a datetime, no warnings | Chosen for startup. |
| `session.query(Model).all()` (legacy) | Runs | Runs once mappers resolve; emits `RemovedIn20Warning` | Deliberately untouched — see "What is deferred". |
| Raw `sqlite3.connect()` in [db/qtl_maint.py](../db/qtl_maint.py) | n/a | n/a | Out of scope: not SQLAlchemy at all, so no API change can affect it. |

Two rows above depend on a fully resolved mapper registry, which the startup path does not have - a
mapper-bound shape raises `InvalidRequestError` about an unlocatable `'Sample'` there rather than
running (see "Why `Sample` in particular"). The table read is the only row that needs no registry.

### Warnings review against the recorded reference

The plan requires a warning comparison rather than an assumption that nothing new appeared. Both
seeded databases were driven through startup and through `api/qtl/qtl.py::_describe` with
`SQLALCHEMY_WARN_20=1` on each stack, and compared:

| Call | Frozen reference | Bridge |
| --- | --- | --- |
| `study_data_db_init` (startup over the tree) | `datetime.datetime(2019, 4, 17, 8, 30, 15)` | Identical value. |
| `qtl._describe('IGH', provider)` | `('IGH', ['P1'], {'P1': {'article_url': …, 'help_url': …}})` | Identical value and shape. |

No deprecation warning named either adapted read path on either stack. That comparison is now
executable rather than a one-off measurement: `AdaptedReadsAreQuietTests` in
[test_disposable_databases.py](../tests/unit/test_disposable_databases.py) reproduces both calls with
the review flag set and fails if any `RemovedIn…` warning surfaces from them, which also catches the
case where a later edit reintroduces a deprecated shape.

## Tests added by this ticket

[test_disposable_databases.py](../tests/unit/test_disposable_databases.py) is the new unit module.
Its argument is that these checks should look at what reaches the database rather than at what comes
back, so an adaptation that quietly changes SQL or type binding cannot pass unnoticed:

- A guard that every statement `_describe` hands `execute()` is a text construct, so a future edit to
  raw SQL there is visible as a change of shape and not just of spelling.
- A fresh-interpreter startup guard, because the mapper-resolution failure above depends on import
  order at process start and cannot be exercised by an in-process test that has already imported API
  modules.
- The schema top-up checks (`sample`/`allele` column additions), including its idempotence, its skip
  behavior for databases without a `sample` table, and its treatment of non-database files.
- Failure behavior on disposable databases: a directory path produces the same `OperationalError`
  class on both stacks (a nonexistent *file* path silently succeeds, because sqlite creates an empty
  database, so that case must not be used as the failure test), and session lifecycle through
  `ContentProvider.get_session()`/`close_session()` is asserted on the behavior it has — same session
  while active, renewed on close, `ResourceClosedError` after a full close.
- Writes are checked by re-reading from a second engine rather than trusting the session, so "committed"
  means visible to something else.

The suite passes on both stacks; the numbers recorded in [evidence below](#suite-results) came from
the repository's own harness, run per environment so results cannot overwrite one another.

## What is deferred, and why

- **Legacy `session.query(...)` across `api/genomic/genomic.py` and the rest of `api/qtl/qtl.py`.**
  It still runs on SQLAlchemy 1.4 once mappers resolve, but it is deprecated there and removed in 2.0.
  Substituting `select([column])` for it was rejected because that list form is itself on the removal
  list, so the replacement would buy a warning instead of removing one; bare-column selects are not
  portable across this bridge at all. The API-shape work belongs with [ticket 16](https://github.com/williamdlees/digby_backend/issues/43),
  which covers coordinated framework and database compatibility changes, where the surrounding
  transaction handling can be reviewed in one pass.
- **Any change to `requirements.txt` or to the frozen reference pins.** The bridge's whole value is
  that the reference stays measurable; moving either now would make this ticket's evidence unreproducible.
- **Filters 0.13 as the new frozen pin**, per the note above, pending a maintainer decision.

## What remains unverified

Not claimed by this document:

- Integration scenarios requiring provisioned study data or external services were not run; they stay
  separate from the self-contained suites, as the plan requires, and belong to release evidence in
  [ticket 20](https://github.com/williamdlees/digby_backend/issues/47).
- Deployment-stack validation on Windows and the real Linux service, including background processing,
  belongs to [ticket 21](https://github.com/williamdlees/digby_backend/issues/48). Local test success
  on either environment does not substitute for it.
- Whether the final SQLAlchemy 2.x stack preserves these adapted shapes once `select()` and the mapper
  registry behave as they do there; that is ticket 16's work, and this bridge only says what breaks
  without it.

## Suite results

Both environments were driven with the same command from the repository root, one after the other, so
neither run can overwrite the other's results and a reader can compare like with like. The counts are
the harness's own report per suite:

```bash
/home/agent/miniconda/envs/digby_backend39/bin/python tests/run_tests.py
/home/agent/miniconda/envs/digby_sa14_transition/bin/python tests/run_tests.py
```

| Measure | Frozen reference (SA 1.3) | Bridge (SA 1.4) |
| --- | --- | --- |
| Harness success | true | true |
| Suites run | 23 | 23 |
| Tests run | 565 | 565 |
| Failures / errors | 0 / 0 | 0 / 0 |
| Skipped | 0 | 0 |
| Per-suite test counts identical to the reference | — | yes, suite by suite |

The suite containing this ticket's tests is `tests.unit.test_disposable_databases` (18 tests) and it
is green in both environments; without it the two runs would be the same 547 tests. `flake8` over the
changed files is clean in both environments too, checked separately because a lint pass on one stack
does not say anything about the other's import order or tooling versions.

Two things the harness also reported, recorded here so they are not mistaken for approvals:

- The behavioral baseline gate ran and measured (`tests.unit.test_baseline_gate`, 29 tests), but it is
  *not* enforcing a coverage floor yet: `enforced` is empty and both line (proposed 51.0%) and branch
  (proposed 37.7%) floors are listed as pending approval, matching the plan's stance that floors are
  set after measuring and before migration.
- Report coverage measured against [api/reports/reports.json](../api/reports/reports.json) is
  identical between the two environments, so nothing in this ticket changed which implementations are
  in or out of that scope.

What these numbers do and do not prove: they establish that adapting the three call sites did not move
any accepted self-contained outcome, on either stack. They say nothing about integration scenarios, real
study data, deployed services, or Windows — see [what remains unverified](#what-remains-unverified).

## What this ticket deliberately did not change

- [requirements.txt](../requirements.txt) and every pin in it.
- [docs/python-3.9-reference.md](python-3.9-reference.md) — the frozen reference, including its warning baseline.
- The known-working `digby_backend39` environment. It was read from, never written to.
- Public request/response contracts, scientific results, schema and stored data contents: no transformation was introduced, which is what keeps this bridge separable from the deliberate changes the plan routes elsewhere.

One behavior difference is worth naming rather than burying. The startup read used to be a `.one_or_none()`
over `details`, so a table holding more than one row raised; it now takes the first row. No test covered
duplicates, no dataset in this repository or its fixtures holds two rows, and no schema change is
required for either shape. It is recorded here because a silently dropped exception is not a thing to
trade away quietly.

## Approval checkpoints (pending)

- Which revision and dependency set the frozen reference should remain at, now that filters >= 0.13 is
  known to be required by SQLAlchemy 1.4+.
- Agreement on the adapted read shapes above as the contract for ticket 16's 2.x migration, in
  particular the `Details.__table__.select()` startup read and its datetime typing.
