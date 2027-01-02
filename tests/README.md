# Running tests

The application uses `unittest` with an isolated suite runner and coverage.py.
The default group is called **self-contained regression tests**: it may exercise
Flask requests and real in-memory databases without relying on a deployed service
or externally provisioned study data. The directory and command names remain `unit`.
Legacy `test_runner.py` and its report definitions are not part of this framework.
Python 3.14 is the default runtime for development and CI; Python 3.9 measurements
elsewhere in this repository are historical, not the current test baseline.

## Regression-test policy

The [Python 3.14 migration plan](../docs/python-3.14-migration.md) records the
historical buildout sequence and acceptance gates.

- The historical Python 3.9 reference and its measured reproduction are recorded
  in [docs/python-3.9-reference.md](../docs/python-3.9-reference.md). The active
  Python 3.14 runtime uses [requirements.txt](../requirements.txt), checked by
  [test_requirements.py](unit/test_requirements.py). Test dependencies, including
  pytest, are installed from [requirements-test.txt](../requirements-test.txt).
- Prioritize authentication, sample/sequence filtering, genotype computation,
  API v1 metadata, QTL/refbook results, and database-building paths affected by
  dependency upgrades.
- Use small, synthetic fixtures that exercise actual computations and queries.
  Mock external boundaries, not the behavior being verified.
- Derive expected outcomes from understandable cases and accepted domain rules.
  Do not automatically bless every current output as correct.
- Compare discrete results and public contracts exactly. Approve tolerances only
  for identified floating-point calculations.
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

The commands below use Windows Command Prompt (CMD). From the repository root,
create the Python 3.14 environment once; if it already exists, skip `conda create`
and activate it:

```cmd
cd /d D:\Research\digby_backend
conda create -n digby_backend314 python=3.14
conda activate digby_backend314
python -m pip install -r requirements-test.txt
python tests\run_tests.py
python check_background_processing.py
```

The runtime pins and their validation history are described in
[docs/python-3.14-runtime.md](../docs/python-3.14-runtime.md).
`check_background_processing.py` is the executable initialization check for the application and
background processing; it overrides only the broker/backend transports for its worker probe, so
no service is required, and it records what stays unverified until real integration runs.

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
`conda run --no-capture-output -n digby_backend314`. Run Conda commands sequentially.

## Generating AIRR models

With the test requirements installed, run `python vdjbase_create_airr_classes.py`
from the repository root. It regenerates [miairr_mixin.py](../db/miairr_mixin.py),
[vdjbase_airr_model.py](../db/vdjbase_airr_model.py), and
[genomic_airr_model.py](../db/genomic_airr_model.py) from
[vdjbase_airr_schema_defs.csv](../db/vdjbase_airr_schema_defs.csv). Attribute
names and generated Python syntax are checked before any output is written.
Review generated changes rather than editing them by hand. The self-contained
suite verifies that regeneration matches the checked-in models.

## Self-contained regression tests

Unit suites live in [unit](unit). They cover Swagger declarations and endpoint
responses, authentication and refresh contracts, API v1 validation handling, VDJbase
statistics, QTL results, refbook results, database builders, registered reports,
transactions, and test-runner failure behavior. The refbook suite exercises sunburst
source counts and tree clustering through real routes and synthetic databases.
[test_dataset_info.py](unit/test_dataset_info.py) checks that repertoire and genomic
dataset statistics serialize correctly through their HTTP endpoints, including missing values.
[test_genomic_relationships.py](unit/test_genomic_relationships.py) checks association
creation, metadata, deletion and mapper warnings. Genomic sample/sequence and
feature/sequence collections are association proxies backed by link objects, not ORM
`relationship()` attributes; ORM joins and eager-loader options should use the
underlying association relationships instead.

[test_system_auth.py](unit/test_system_auth.py) pins the auth contract through real Flask
requests: accepted and rejected credentials, exact response fields for login and refresh success,
and missing, malformed, expired, wrong-purpose and cross-secret tokens. Login is pinned over both
supported credential transports (issue #72): the JSON-body POST endpoint and the legacy URL-path
GET kept for client cutover, sharing one contract through `LoginContractMixin`;
`LoginCredentialLoggingTests` pins that credentials never reach application log output, and
[docs/login-credentials.md](../docs/login-credentials.md) records the proxy/web-server log
redaction those tests cannot cover. For the refresh endpoint,
missing or expired credentials return 401; malformed, wrong-purpose and foreign-signature tokens
return 422. The protected-route decorator can also return 403 for unauthorized requests; do not
assume refresh responses apply to every route. These are current contracts, not the historical
3.9 invalid-refresh 500 responses.

The one-off 3.9/3.14 comparison scripts, fixtures and reports are retired; their
last tracked versions are available in Git at revision `d15cb75`. The #112
QTL/refbook rerun recorded 22 passes, but the original #110 comparison's missing
main-probe records and input-provenance discrepancy were not resolved. Git does
not preserve external datasets, service state or missing records, so these
historical comparisons are not necessarily reproducible. The ongoing synthetic
regression tests do not replace representative-data or service-backed validation.

[support.py](support.py) loads the application with [test_config.cfg](test_config.cfg),
not your local `secret.cfg` or `config.cfg`. Database discovery and MADC startup
are mocked, external logging is disabled, output files use a temporary directory,
and unmocked outbound HTTP requests fail explicitly. No running Flask server,
study datasets, RabbitMQ, Redis, R, or production credentials are needed.
The test configuration leaves the username and password empty, permitting anonymous access to
protected routes; authentication tests temporarily configure synthetic credentials and signing
keys to exercise login and refresh behavior. Do not use the test configuration for deployment.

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

Inspect missed core branches and scenario coverage when evaluating changes; keep unit-only
and combined results distinct because they measure different paths. Reports are ignored by
Git and regenerated on each run.

## Coverage floors

[gates.json](gates.json) sets the enforced floors for overall self-contained
coverage: 52.0% line and 38.5% branch. They are slightly below the Python 3.14
CI baseline of 52.8% line and 39.4% branch measured on commit `d751edc`
([workflow run](https://github.com/williamdlees/digby_backend/actions/runs/52826804649)).
The registry-scoped report figures remain informational.

The default test run fails if either floor is missed, a metric is unavailable,
or the floor file is missing or invalid. `summary.json` records the floors and
any failures or configuration error in `coverage_gate`. Integration-only and
`--all` runs report coverage but do not apply the unit floors: they measure
different paths. The CI unit job runs the default command, so floor failures
also fail the Actions run.

Adjust floors deliberately when the measured code or test scope changes; coverage
percentages alone do not demonstrate behavioral correctness. Floating-point
tolerances remain in the individual test assertions, with their rationale in the
tests; they are not controlled by the coverage-floor configuration.

The historical baseline on which the initial proposals were based — 543 tests across 34 self-contained
suites at 51.0% line and 37.7% branch coverage on Python 3.9.25, plus per-area scenario
checklists, disagreement classifications and inspected missed branches — is documented
in [docs/python-3.9-behavioral-baseline.md](../docs/python-3.9-behavioral-baseline.md).
It is not a current Python 3.14 measurement or an approval; use the latest generated
reports for current results.

## GitHub Actions

[tests.yml](../.github/workflows/tests.yml) runs the same unit-test command on pushes,
pull requests, and manual dispatch, using Python 3.14 on Ubuntu and Windows. Each
platform installs the application/test requirements and uploads a separate
test/coverage report even after test failures. A separate Ubuntu lint job uploads
its report and remains non-blocking while existing findings are triaged. Neither
job needs repository secrets or live study data. The workflow reports failures
after a push and does not itself protect or block the branch.

A separate integration CI job requires provisioned, non-sensitive fixtures and
MADC access; no such job is enabled until those prerequisites are available.

## Release validation

Before release, use the Python 3.14 release candidate and:

1. Run the self-contained suite and `python check_background_processing.py`, and
   inspect failures, skips and coverage. The background check uses
   in-memory transports and does not verify deployed services.
2. Run the integration suite against representative development copies of study
   data and MADC. Record the data and service context, results and any skips
   without publishing private data or credentials. A missing prerequisite is
   unverified, not a pass.
3. Exercise deployed critical capabilities on the actual deployment stack,
   including database access, server and worker startup, and real broker/result
   services and report processing where used. A skip is acceptable only when the
   capability is genuinely absent from the deployment.
4. Check the existing backup and recovery plan before deployment, especially
   because startup may update database schemas.

Self-contained CI alone does not establish release readiness; retain the
integration and deployment evidence alongside the release decision.
