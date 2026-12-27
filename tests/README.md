# Running tests

The application uses `unittest` with an isolated suite runner and coverage.py.
Legacy `test_runner.py` and its report definitions are not part of this framework.

## Setup

The commands below use Windows Command Prompt (CMD). From the repository root:

```cmd
cd /d D:\Research\digby_backend
conda activate digby39
python -m pip install -r requirements-test.txt
```

Python 3.9 is the currently validated runtime. Do not switch this environment to
Python 3.14 until the application dependency migration is complete.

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
`conda run --no-capture-output -n digby39`. Run Conda commands sequentially.

## Unit tests

Unit suites live in [unit](unit). They cover Swagger declarations and endpoint
responses, JWT refresh authentication, API v1 validation handling, VDJbase
statistics, QTL project links, and test-runner failure behavior.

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

- `summary.json`: overall success, per-suite results, test and skip counts.
- `coverage.json`: detailed machine-readable coverage.
- `coverage.xml`: coverage for CI tooling.
- `html\index.html`: browsable coverage with missed lines and branches.

The terminal table combines lines and branches, followed by separate overall
line and branch percentages and counts. JSON/HTML reports provide per-file details.

[.coveragerc](../.coveragerc) includes unimported modules explicitly because many
application folders are namespace packages. Coverage includes application and
database-building code, including legacy report implementations, but excludes
tests, configuration, static/sample files, generated Pydantic models, and the
generated MiAIRR mixins. Model declarations and import-time execution can still
contribute coverage; executed lines are not proof of tested behavior.

There is no minimum coverage gate initially. Keep unit-only and combined results
distinct when comparing coverage; they measure different sets of exercised paths.
Reports are ignored by Git and regenerated on each run.

## GitHub Actions

[tests.yml](../.github/workflows/tests.yml) runs the same unit-test command on pushes,
pull requests, and manual dispatch, using Python 3.9 on Ubuntu. It installs the
application/test requirements and uploads test/coverage reports even after test
failures. It does not need repository secrets or live study data.

To require passing tests before merging, configure a repository branch protection
rule or ruleset to require the `Unit tests (Python 3.9)` status check after its first
run. Adding the workflow alone does not enable merge protection.

Real-data integration tests remain opt-in locally. A separate integration CI job
requires provisioned, non-sensitive fixtures and MADC access; no such job is
enabled until those prerequisites are available. Add Python 3.14 to CI only after
its dependency migration and local validation.
