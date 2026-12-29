# Running tests

The application uses `unittest` with an isolated suite runner and coverage.py.
The default group is called **self-contained regression tests**: it may exercise
Flask requests and real in-memory databases without relying on a deployed service
or externally provisioned study data. The directory and command names remain `unit`.
Legacy `test_runner.py` and its report definitions are not part of this framework.

## Agreed buildout policy

The [Python 3.14 migration plan](../docs/python-3.14-migration.md) records the
approved sequence and acceptance gates. This policy describes planned work,
not additional tests or compatibility already established.

- Reconcile and freeze the known-working Python 3.9 source/dependency reference
  before accepting a behavioral baseline. [docs/python-3.9-reference.md](../docs/python-3.9-reference.md)
  records that frozen manifest, its measured reproduction, warning baseline, and which approval
  checkpoints remain open; keep it in step with `requirements.txt`, which
  [test_reference_freeze.py](unit/test_reference_freeze.py) enforces.
- Prioritize authentication, sample/sequence filtering, genotype computation,
  API v1 metadata, QTL/refbook results, and database-building paths affected by
  dependency upgrades.
- Use small, synthetic fixtures that exercise actual computations and queries.
  Mock external boundaries, not the behavior being verified.
- Derive expected outcomes from understandable cases and accepted domain rules.
  Do not automatically bless every current output as correct.
- Compare discrete results and public contracts exactly. Approve tolerances only
  for identified floating-point calculations before migration comparisons.
- Validate database-builder artifacts, including schema and stored records,
  rather than only process exit codes.
- Require self-contained CI checks for pull requests and representative-data
  and service integration evidence for release approval. Prefer public data;
  use authorized private data only for coverage gaps.

### Report scope

Only report implementation modules named under `reports` in the active
[report registry](../api/reports/reports.json) are in scope for new report coverage.
Exercise shared helpers where needed to verify those registered reports.
Unregistered legacy report implementations are outside this buildout, but are
not authorized for removal or behavior changes.

The registry is the source of truth, rather than a copied list of report names.
Check its declared formats and parameters when defining report scenarios.
This is separate from the excluded legacy `test_runner.py` and `test_def.yaml`.

## Setup

The commands below use Windows Command Prompt (CMD). From the repository root:

```cmd
cd /d D:\Research\digby_backend
conda activate digby_backend39
python -m pip install -r requirements-test.txt
```

Python 3.9 is the currently validated runtime. Do not switch this environment to
Python 3.14 until the application dependency migration is complete.

### Python 3.14 candidate environment

Issue #45 builds the first clean Python 3.14 runtime and records it in
[../docs/python-3.14-runtime.md](../docs/python-3.14-runtime.md), including its proposed
dependency pins (pending approval) and the evidence behind them. From a fresh conda base:

```cmd
conda create -n digby_backend314 python=3.14
conda activate digby_backend314
python -m pip install -r requirements-test-3.14.txt
python tests\run_tests.py
python check_background_processing.py
```

`check_background_processing.py` is the executable initialization check for the application and
background processing; it overrides only the broker/backend transports for its worker probe, so
no service is required, and it records what stays unverified until real integration runs. The
frozen `digby_backend39` environment above remains fully supported in parallel while pins await
approval.

## Single-command test runs

```cmd
python tests\run_tests.py
```

This discovers all `test_*.py` files under `tests\unit`, runs each module in its
own process, continues through test failures, and reports overall success or
failure plus combined line and branch coverage. Exit code 0 means all discovered
suites and coverage generation succeeded. Test failures, empty discovery, and
coverage errors return a nonzero exit code.

To run real-data integration tests, or both categories:

```cmd
python tests\run_tests.py --integration
python tests\run_tests.py --all
```

The categories remain isolated, including in `--all` mode. Integration discovery
does not reuse the unit tests' mocked application.

Without activating Conda, prefix a command with
`conda run --no-capture-output -n digby_backend39`. Run Conda commands sequentially.

## Self-contained regression tests

Unit suites live in [unit](unit). They cover Swagger declarations and endpoint
responses, authentication and refresh contracts, API v1 validation handling, VDJbase
statistics, QTL project links, and test-runner failure behavior.

[test_system_auth.py](unit/test_system_auth.py) pins the auth contract through real Flask
requests: accepted and rejected credentials, exact response fields for login and refresh success,
and missing, malformed, expired, wrong-purpose and cross-secret tokens. The last group is pinned
at *reference* behavior rather than approved contracts — the frozen Python 3.9 runtime answers
those with HTTP 500 and a generic message because flask-restx's generic error handler wins over
flask-jwt-extended's JSON callbacks. Their docstrings say so, and issue #71 tracks the change that
should make them 401/422 rather than bundling it into this baseline. Non-`Bearer` `Authorization`
values sit outside that pinning: they never reach token parsing, so they already answer the
intended 401.

[support.py](support.py) loads the application with [test_config.cfg](test_config.cfg),
not your local `secret.cfg` or `config.cfg`. Database discovery and MADC startup
are mocked, external logging is disabled, output files use a temporary directory,
and unmocked outbound HTTP requests fail explicitly. No running Flask server,
study datasets, RabbitMQ, Redis, R, or production credentials are needed.

To run a single suite without coverage:

```cmd
python -m unittest tests.unit.test_system_auth -v
```

New unit tests should use `from tests.support import load_app` and call
`load_app()` before importing application modules. They must mock external
requests themselves when testing HTTP integrations.

## Integration tests

Integration suites live in [integration](integration) and use Flask's test client;
no running Flask server is required. They use the same safe test configuration,
but initialize real study databases and retrieve the MADC index.

Required fixtures:

- `static\study_data\VDJbase\db\Human\IGH\db.sqlite3`, containing studies and samples.
- The `static\study_data\Genomic\db` directory and any genomic datasets being tested.
- Matching sample/download files under
  `static\study_data\VDJbase\samples\Human\IGH`.
- Network access to MADC and an available Human IGH repertoire index.

Use a development copy of study data: application startup can update older
database schemas. Do not point these tests at production databases.

To use data outside the repository or a different MADC service:

```cmd
set DIGBY_TEST_STATIC_PATH=D:\Research\digby_test_data\static
set DIGBY_TEST_MADC_URL=https://madc.vdjbase.org
python tests\run_tests.py --integration
```

These overrides apply only to integration initialization. Missing required data,
an empty study database, or an unavailable Human IGH MADC index fails the suite.
Startup HTTP requests have a 30-second timeout. Individual optional checks, such
as haplotype downloads where no files exist, may still skip; inspect the summary.

New integration tests should call `load_app(integration=True)` before importing
application modules.

## Reports and coverage

Reports are written to `tests\results\unit`, `tests\results\integration`, or
`tests\results\all`, according to the selected mode:

- `summary.json`: overall success, per-suite results, test and skip counts, plus a
  `report_coverage` block holding the registry-derived scope and both coverage views.
- `coverage.json`: detailed machine-readable coverage.
- `coverage.xml`: coverage for CI tooling.
- `html\index.html`: browsable coverage with missed lines and branches.

The terminal output shows overall line and branch percentages first, then the same
figures restricted to the registry-scoped report denominator (see Report scope above),
with the number of unregistered implementations excluded named in the label. JSON/HTML
reports keep per-file detail for every measured module; scoping changes only what is
reported as "report code", never what is removed from measurement.

[.coveragerc](../.coveragerc) includes unimported modules explicitly because many
application folders are namespace packages. Coverage includes application and
database-building code, including legacy report implementations, but excludes
tests, configuration, static/sample files, generated Pydantic models, and the
generated MiAIRR mixins. Model declarations and import-time execution can still
contribute coverage; executed lines are not proof of tested behavior.

Scoping is a reporting rule over unchanged measurement. `.coveragerc` still measures
every application module it names, including the unregistered legacy report
implementations; `report_scope` then subtracts those that are not registered from the
denominator it reports. Shared helpers exercised by registered reports (`report_utils.py`,
`reports.py`, `genotypes.py`) and non-report modules such as `report_runner.py` stay in the
scoped denominator, so shrinking scope cannot be mistaken for lost coverage.

The first unit run after this landed gave a comparable before/after pair: overall 18.0%
line coverage (1779/9902 statements, 2.0% branches at 83/4186); registry-scoped report code
19.5% line coverage (1779/9132 statements, 2.2% branches). The 770-statement and 394-branch
difference is nine unregistered implementations with zero measured coverage, not new tests
passing. Always quote both numbers together when discussing a scope change.

There is no minimum coverage gate initially. Baseline acceptance is based on an
approved scenario checklist covering normal behavior, relevant empty/invalid
inputs, and decision boundaries for each prioritized area. Inspect missed core
branches and approve any coverage floors after measuring that baseline, before
migration begins. Keep unit-only and combined results
distinct when comparing coverage; they measure different sets of exercised paths.
Reports are ignored by Git and regenerated on each run.

## Baseline gate

[gates.json](gates.json) is the machine-readable record of what has been measured,
proposed, and approved for this repository. Its `floors` hold one entry per
coverage metric and scope (`unit` or `all`); its `tolerances` inventory every suite
that uses approximate comparisons, so a new tolerance cannot widen an existing
approval unnoticed. The spec is validated strictly at load: a foreign schema version,
an unknown metric, a value outside (0, 100], or an approved entry missing its
`approval` reference is rejected before any floor is compared to anything.

Only `"approved": true` entries with a non-empty `approval` decision reference are
enforced against measured coverage — those print `GATE FAILED:` and fail the run. An
unapproved entry instead prints `pending approval: unit line_percent awaits approval
(proposed 51.0)` and changes no exit code, because a proposed floor that decides
outcomes before review becomes policy by accident while a floor nobody checks looks
like protection but does nothing. `summary.json` records both states separately under
`gates.enforced` and `gates.pending`, so a summary cannot be read as claiming coverage
was checked when it was only reported.

To approve a floor, set its `value` to the percentage being enforced, flip
`"approved": true`, and put the decision reference (issue or ticket) in `approval`.
Do not reuse an entry that is still pending for a different purpose. To add a
tolerance, record it with the suite name, the calculations it relaxes and why; approve
it the same way.

The measured baseline this spec proposes against — 543 tests across 34 self-contained
suites at 51.0% line and 37.7% branch coverage on Python 3.9.25, plus per-area scenario
checklists, disagreement classifications and inspected missed branches — is documented
in [docs/python-3.9-behavioral-baseline.md](../docs/python-3.9-behavioral-baseline.md).
That document approves nothing; the approval checkpoints it lists are where the gates
above come from.

## GitHub Actions

[tests.yml](../.github/workflows/tests.yml) runs the same unit-test command on pushes,
pull requests, and manual dispatch, using Python 3.9 on Ubuntu. It installs the
application/test requirements and uploads test/coverage reports even after test
failures. It does not need repository secrets or live study data.

[tests-3.14.yml](../.github/workflows/tests-3.14.yml) runs the identical regression
and coverage command on Python 3.14 (issue #46). This workflow exists to validate the
Python 3.14 migration stack and enable temporary comparison between the frozen 3.9
reference and the 3.14 candidate. It does not create permanent dual-runtime support;
once migration Phase 5 completes, this workflow will be replaced or retired in favor
of the approved runtime.

To require passing tests before merging, configure a repository branch protection
rule or ruleset to require status checks after their first run:
- For Python 3.9 validation: require `Unit tests (Python 3.9)` from [tests.yml](../.github/workflows/tests.yml)
- For Python 3.14 validation: require `Regression and coverage (Python 3.14)` from [tests-3.14.yml](../.github/workflows/tests-3.14.yml)

Adding the workflow alone does not enable merge protection. Branch protection requires
repository admin permissions and GitHub OAuth token scopes beyond standard PAT access;
configure it manually through repository settings or with elevated credentials.

Real-data integration tests remain opt-in locally, but required integration
evidence is not optional for release approval. Every deployed critical capability
needs an executed passing scenario; a skip is acceptable only when that capability
is genuinely absent from the deployment. Missing prerequisites are not passes.

A separate integration CI job
requires provisioned, non-sensitive fixtures and MADC access; no such job is
enabled until those prerequisites are available. Python 3.14 is now available in CI
via [tests-3.14.yml](../.github/workflows/tests-3.14.yml) for migration validation,
but full integration testing requires the same provisioned fixtures as Python 3.9.
