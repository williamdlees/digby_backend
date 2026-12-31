# Python 3.14 runtime

Python 3.14 is now the default runtime. The dependency pins described below are
in [requirements.txt](../requirements.txt); [requirements-test.txt](../requirements-test.txt)
adds the test tooling. Historical comparison manifests remain available in git.
Deployment and service-backed checks are still separate from this change.

Issue #45 of [the migration plan](python-3.14-migration.md) builds the first clean Python 3.14
runtime: a reproducible environment with mutually compatible, supported dependency versions,
including background processing, plus the executable checks that establish application and
worker initialization in self-contained operation.

The measurements below are historical evidence, not a claim that deployment has
been verified. Current coverage floors are described in [the testing README](../tests/README.md).

## Environment build

Create the runtime from a clean conda base (the measurements below used Python 3.14.10 and
3.14.11):

```cmd
conda create -n digby_backend314 python=3.14
conda activate digby_backend314
python -m pip install -r requirements-test.txt
```

`requirements-test.txt` layers test tooling on top of `requirements.txt`, the
runtime manifest. Installing only the latter yields a runtime environment without test
dependencies. On Linux, prefix commands with `/path/to/conda/envs/digby_backend314/bin/python`
when not activating the environment first.

Verify the environment and its background processing:

```cmd
python check_background_processing.py
python tests\run_tests.py
```

`check_background_processing.py` exits 0
only when every initialization check passes (see below). Neither needs RabbitMQ, Redis, a MySQL
server, study datasets, or production credentials.

## Manifest layout

- `requirements.txt` — runtime manifest: every distribution recorded in the
  environment where the full suite passed, transitive pins included for exact reproducibility.
- `requirements-test.txt` — test tooling layered on the runtime manifest, including pytest.

## Dependency decisions

Each group below lists the selected pin, the evidence it rests on, and any carried-forward floor
or constraint from earlier measurement tickets ([web-auth-db-compatibility.md](web-auth-db-compatibility.md),
[num-model-compatibility.md](num-model-compatibility.md), [sqlalchemy-1.4-transition.md](sqlalchemy-1.4-transition.md)).

| Group | Proposed pin | Evidence / constraint |
| --- | --- | --- |
| Web stack | Flask 3.1.3, Werkzeug 3.1.9, Jinja2 3.1.6, blinker 1.9.0, itsdangerous 2.2.0 | The #43 compatibility floor held; the mail-log handler was ported off removed `flask.globals._app_ctx_stack` internals in this ticket's change set (see commit). Flask-Cors/flask-restx moved with the measured flask-stack floor. |
| ORM | SQLAlchemy 2.0.59, sqlalchemy-filters 0.13.0, Mako 1.4.3, Alembic 1.20.1 | Deliberately pinned below the resolver's newest candidate (2.1.x) as a conservative measured lineage; cross-stack query-shape rules from #42/#43/#44 were kept version-neutral so both stacks stay green (dict-form `case`, legacy `session.query` reads, raw-connection session binds). |
| Background processing | celery 5.7.0, kombu 5.7.0, amqp 5.4.2, billiard 4.3.2, redis 8.2.1, pika 1.5.2, prompt_toolkit/wcwidth (transitive) | Task registry, ContextTask fallback semantics, and an in-process WorkController worker over a memory transport all verified on this stack (below). Service-backed behavior is recorded as unverified until real integration runs (#48). |
| Scientific stack | numpy 2.6.0, scipy 1.18.1, pandas 3.1.2, biopython 1.89, receptor_utils 0.0.70, lxml 6.2.1, PyYAML 6.0.5 | receptor_utils 0.0.70 removes the `Bio.Align.AlignInfo` dependency that previously blocked Biopython 1.89. pandas: full-suite green on 3.1.2 was the selection evidence, with 2.3.3 documented as fallback if approval prefers the conservative option. numpy/scipy move as a pair. |
| App integrations | PyJWT 2.15.1, Flask-JWT-Extended 4.7.4, pydantic 2.14.4 (+ transitive), httpx/requests, jsonschema family | Measured under the green 3.14 suite; auth contract pinned in `test_system_auth.py` unchanged. |
| Database drivers | mysqlclient 2.3.2 | Installed and importable on this stack; production-style access against a real MySQL server remains unverified until deployment validation (#48). |

No new dependency was added that the frozen manifest does not already carry; the set is the same
shape as `requirements.txt`, re-pinned to 3.14-compatible, supported versions.

## Verification evidence

- **Biopython 1.89 and receptor_utils 0.0.70**: the Python 3.14.11 self-contained
  CI test command passed 592 tests with no skips; repository flake8 and `pip check`
  passed. Validation used a temporary environment inheriting the existing Conda
  environment's packages, including the MySQL driver, with the two updated packages
  installed locally. A separate clean Python 3.14 Docker container with
  `build-essential`, `default-libmysqlclient-dev` and `pkg-config` installed all
  requirements, passed `pip check` and imported Biopython, receptor_utils and
  MySQLdb. The initial clean WSL install lacked the MySQL development files.
- **Full self-contained suite**: all 23 suites passed with 565 tests and 0 skipped on both the
  measured `digby_backend314` environment (Python 3.14.10) and a clean environment rebuilt only
  from the two manifests (Python 3.14.11, every pin resolved from wheels with no source builds).
- **Coverage** (latest clean-environment run): overall 51.2% line (5102/9956 statements),
  38.2% branch (1602/4192); registry-scoped report code 55.5% line (5102/9192), 42.2% branch
  (1602/3800). The earlier measured-environment run reported identical scoped figures before the
  initialization check landed, so nothing regressed between them. `check_background_processing.py`
  contributes ~81 statements at 0% coverage to the overall denominator because unit suites do not
  import it; that is expected for a standalone executable and is why the overall figure moved down
  while scoped report-code figures stayed flat. At the time, the proposed coverage floors were
  not enforced; see [the testing README](../tests/README.md) for the current floors.
- **Frozen-reference cross-stack**: the edited suites (`test_vdjbases_stats`,
  `test_disposable_databases`, `test_qtl_results`) were re-run on `digby_backend39` and stayed
  green, confirming every adapted query shape is version-neutral.
- **Background-processing initialization** (`check_background_processing.py`, executable): boots
  the application through the unit harness; verifies `extensions.run_report` registration and
  ContextTask patch semantics (a direct task invocation outside Flask context gains app context);
  starts a real WorkController worker, publishes a probe task through it over an overridden
  in-process kombu memory transport, observes execution via a filesystem artifact, and shuts the
  worker down cleanly. Passes on both stacks.

## Unverified until genuine integration execution

Recorded here so mocked startup is never mistaken for service correctness:

- brokered delivery to the configured `pyamqp://` endpoint and result retrieval from the
  `redis://` backend — the initialization check overrides both transports; real RabbitMQ/Redis
  behavior remains unverified (tracked by issue #48).
- report execution end-to-end through the deployed worker queue, including the `time_limit=600`
  solo-worker runtime limits.
- production-style MySQL access (`mysqlclient` install/import is verified; live-server queries are not).
- deployment-stack validation under Windows development and the Linux deployment stack (Phase 5).

## Current status

The Python 3.14 pins are now the default manifest. Production deployment and
service-backed validation remain separate from that manifest change.
