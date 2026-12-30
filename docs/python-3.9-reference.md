# Frozen Python 3.9 reference

**Historical record:** the commands, measurements and approval status below
describe the Python 3.9 reference, not current setup or test results. The current
`requirements.txt` targets Python 3.14; the original Python 3.9 manifest is
available at revision `c258641`. See [the testing README](../tests/README.md)
for current setup and release validation.

Ticket 1 of [the Python 3.14 migration plan](python-3.14-migration.md) freezes a reproducible
source and dependency reference so that later tickets compare scientific results, public contracts
and warnings against one agreed baseline instead of against whatever environment happens to be
installed at the time.

This document records what was measured in this repository and which environments it was measured
in. It does **not** record approvals: nothing below has been signed off by a maintainer, and the
approval checkpoints at the end are listed as pending. A figure that could not be measured is
stated as unverified rather than assumed to pass.

## Authoritative source revision

| Role | Revision | Committed date | Note |
| --- | --- | --- | --- |
| Frozen reference used by this ticket | `c258641` (`master`) | 2026-12-27 | Head of the default branch when the reference was taken. |
| Deployment-snapshot candidate | `3a069bd` (`origin/jun2025stable`) | 2025-06-20 | The only branch in this repository whose name and content read as a deployment snapshot. **Not confirmed** as the revision running in production. |

The revision actually deployed cannot be established from repository contents alone: there is no
application Dockerfile, deployment manifest, or release tag in this tree (`.sandcastle/Dockerfile`
is sandbox tooling, not the deployment), and `master` carries changes that were never validated
against the deployed service. So the table above records a candidate and an explicit gap, not a
determination. Confirming which revision runs in production — and reading its installed dependency
versions — is a maintainer step before Phase 2 comparisons are accepted, and it is the first
approval checkpoint below.

`3a069bd` predates the test framework entirely (its tree has no `tests/` support package), so any
reproduction from that revision also needs the development-side tooling to be supplied separately.

## Dependency reference

### The frozen manifest

[requirements.txt](../requirements.txt) at the frozen revision pins 109 distributions and contains
no comments or blank lines, which makes it a usable freeze: `requirements-test.txt` is exactly that
manifest plus `coverage==7.10.7` and `flake8==7.3.0`. The complete pinned list is reproduced below
in file order so a reader can see the historical freeze without opening the
manifest. It is no longer compared against the active Python 3.14 manifest.

```pins
alembic==1.8.1
amqp==5.2.0
aniso8601==9.0.1
annotated-types==0.7.0
anyio==4.4.0
argcomplete==3.4.0
async-timeout==4.0.3
attrs==23.2.0
Babel==2.15.0
billiard==3.6.4.0
biopython==1.85
black==24.4.2
blinker==1.8.2
celery==5.2.7
certifi==2024.6.2
cffi==1.16.0
charset-normalizer==2.1.1
click==8.1.7
click-didyoumean==0.3.1
click-plugins==1.1.1
click-repl==0.3.0
colorama==0.4.6
cryptography==43.0.0
datamodel-code-generator==0.25.7
Deprecated==1.2.14
dnspython==2.6.1
dominate==2.9.1
email_validator==2.2.0
exceptiongroup==1.2.1
Flask==2.1.2
Flask-Admin==1.6.0
Flask-Babel==2.0.0
Flask-BabelEx==0.9.4
Flask-Bootstrap==3.3.7.1
Flask-Cors==3.0.10
Flask-JWT-Extended==4.4.4
Flask-Login==0.6.2
Flask-Mail==0.9.1
Flask-Migrate==4.0.0
Flask-Principal==0.4.0
flask-restx==1.0.3
Flask-Security-Too==3.4.5
Flask-SQLAlchemy==2.5.1
flask-swagger-ui==4.11.1
Flask-Table==0.5.0
Flask-WTF==1.0.1
genson==1.3.0
gunicorn==22.0.0
h11==0.14.0
httpcore==1.0.5
httpx==0.27.0
idna==3.7
importlib_metadata==8.0.0
inflect==5.6.2
isort==5.13.2
itsdangerous==2.2.0
Jinja2==3.1.4
jsonschema==4.22.0
jsonschema-specifications==2023.12.1
kombu==5.3.7
lxml==5.2.2
Mako==1.3.5
MarkupSafe==2.1.5
mypy-extensions==1.0.0
mysqlclient==2.2.4
numpy==1.23.5
packaging==24.1
pandas==1.5.1
passlib==1.7.4
pathspec==0.12.1
pika==1.3.1
platformdirs==4.2.2
plotly==5.23.0
prompt_toolkit==3.0.47
pycparser==2.22
pydantic==2.8.2
pydevd==2.9.1
PyGithub==2.1.1
PyJWT==2.8.0
PyNaCl==1.5.0
python-dateutil==2.9.0.post0
pytz==2024.1
PyYAML==6.0.1
receptor_utils==0.0.67
redis==4.4.4
referencing==0.35.1
requests==2.28.1
rpds-py==0.18.1
scipy==1.13.1
six==1.16.0
sniffio==1.3.1
speaklater==1.3
SQLAlchemy==1.3.19
sqlalchemy-filters==0.12.0
stringcase==1.2.0
tenacity==8.5.0
toml==0.10.2
tomli==2.0.1
typing_extensions==4.12.2
urllib3==1.26.19
vine==5.1.0
visitor==0.1.3
wcwidth==0.2.13
Werkzeug==2.2.3
wrapt==1.16.0
WTForms==2.3.3
xlwt==1.3.0
zipp==3.19.2
gitignore-parser==0.1.12
```

### Reconciliation against the deployment-snapshot candidate

`requirements.txt` differs between `3a069bd` and the frozen revision in five places. None of them
was chosen here — they are recorded so a reproduction attempt from either side knows what to expect:

| Package | `origin/jun2025stable` | Frozen reference | Relevance |
| --- | --- | --- | --- |
| `biopython` | `1.78` | `1.85` | Direct scientific dependency; changes sequence parsing behaviour. |
| `receptor_utils` | `0.0.44` | `0.0.67` | Imported by genotype, refbook and report paths; a version gap here can change allele calls. |
| `scipy` | absent | `1.13.1` | Used only by [api/refbook/tree.py](../api/refbook/tree.py) for clustering/distance. Absent in the older manifest means those code paths were never exercised there. |
| `gitignore-parser` | absent | `0.1.12` | No application or test module imports it (the only occurrence is the pin itself). It is a candidate for removal at the dependency review, not something this ticket changed. |
| File encoding | UTF-16LE with BOM | UTF-8 without a byte-order mark | A manifest saved as UTF-16 cannot be parsed by `pip` at all: reproduction fails before any dependency question is asked. Normalize it first. |

That last row is the reason [test_requirements.py](../tests/unit/test_requirements.py)
checks encoding and BOM explicitly rather than trusting that a manifest is readable.

### Reconciliation method, and a caveat that changes its answer

Reconciling a manifest against an installed environment requires normalizing distribution names,
because `pip` installs some projects under a different canonical name from the requirement string.
The manifest records `gitignore-parser==0.1.12`, while every environment reports it as
`gitignore_parser` (underscore). A comparison keyed on the literal requirement name therefore
reports a false "missing pin"; normalizing per PEP 503 resolves it to the same distribution.

That is not an abstraction: comparing the wrong way produced exactly this false positive in the
first pass over the reference environment. Any automated comparison of deployment versions against
the manifest has to normalize names the same way, or it will report drift that does not exist — and
hide real drift behind the same noise.

### Reproduction performed

Two Python 3.9 environments were compared against the frozen manifest:

| Environment | Purpose | Result |
| --- | --- | --- |
| Prebuilt `digby_backend39` conda environment | The environment CI and prior tickets validated against | 117 distributions; all 109 pins present at their pinned version |
| Clean virtualenv created from the manifest alone | Independent check that the freeze reproduces without carrying over old state | 117 distributions; all 109 pins present at their pinned version |

The eight distributions in each environment that the manifest does not pin are explainable rather
than unaccounted for: `coverage`, `flake8`, `mccabe`, `pycodestyle` and `pyflakes` come from
`requirements-test.txt`; `pydantic_core` is an unpinned transitive of `pydantic==2.8.2`; and the
one environment-specific entry is either `pip` or `wheel`, depending on how that environment was
bootstrapped. Bootstrap tooling is also what makes the total itself vary between environments —
the reference checkout used for this ticket reports 118 because its environment carries `pip`,
`setuptools` and `wheel`. What must not be read as drift either way: no pin resolved to a different
version in either environment, and none is missing.

Running the self-contained suite in each environment produced identical results: exit 0, 46 tests
passed, 0 skipped, overall line coverage 16.2% (1596/9872 statements) and branch coverage 2.0%
(82/4184 branches), with registry-scoped report code at 17.5% (1596/9108) line and 2.2% (82/3792)
branch. Those counts are a measured baseline, not an approval of scientific correctness — see
[the testing README](../tests/README.md) for what they do and do not cover. The test count was
measured at the frozen revision `c258641` before this ticket added its drift guard, which is three
more: reproducing from this branch reports 49. Neither figure moved coverage, because `.coveragerc`
omits `tests/`, so 16.2% / 17.5% still refer to application code and not to this ticket's
contribution.

Reproducing that on your own machine, from the repository root:

```cmd
python -m venv .venv-reference-39
.venv-reference-39\Scripts\python -m pip install -r requirements-test.txt
.venv-reference-39\Scripts\python tests\run_tests.py
```

On Linux and macOS, prefix each command with `.venv-reference-39/bin/python` instead of the
Windows path. Do not reuse an existing environment for this check; the point is that the freeze
alone is sufficient. Test reports land in `tests/results/unit`, which Git ignores, so reproduction
leaves no repository state behind.

## Warning baseline

A clean self-contained run produced six copies of one `flask-restx` deprecation and two per-suite
coverage notices. The application-site Flask deprecation this baseline originally recorded — the
`attachment_filename`/`download_name` rename in `study_script` — was fixed in issue #70, so it no
longer appears in a current run. The remaining entries follow [the plan](python-3.14-migration.md)'s
Phase 1 ask: identify relevant existing deprecations and temporary exceptions, each with its reason
for appearing and the condition for removing it.

| Warning | Origin | Why it appears | Disposition and removal condition |
| --- | --- | --- | --- |
| `DeprecationWarning`: `jsonschema.RefResolver` is deprecated as of v4.18.0 | [flask-restx](https://github.com/flask-restx/flask-restx) `api.py:23`, imported by every suite | Pinned interaction between `flask-restx==1.0.3` and `jsonschema==4.22.0`; the library still uses the removed-for-deprecation API | Not suppressible without changing one of those two pins, so leave it as an accepted baseline warning. Revisit when the web stack moves (Phase 3, group 1). |
| `CoverageWarning`: no data was collected (`no-data-collected`) | `coverage/control.py`, one per suite that contributes nothing to the measured set | Artifact noise from running suites in separate processes; not a runtime warning and not an application problem | Accept. Do not turn it into a failure, do not confuse it with missing test coverage of real code, and do not treat its count as a metric — it moves with how many suite modules import nothing from the measured set (adding the historical `test_reference_freeze.py` suite raised it from one to two). |

Two further classes of warning are **not** observable from this baseline and must not be treated as
absent:

- Application startup touches study databases and MADC, and report generation and background
  processing reach RabbitMQ, Redis, R and external scientific programs. The self-contained suite
  mocks `db.vdjbase_db.study_data_db_init`, `db.madc.madc_init` and outbound HTTP, so no warning from
  those paths can appear here. Their baseline is unverified.
- Roughly 300 lines under `db/` and `api/` use the legacy `.query(...)` API on SQLAlchemy 1.3.19.
  The figure is a measurement, so it can be re-taken after any edit: `grep -rn "\.query(" --include=*.py db api | wc -l`.
  Deprecation warnings for those surface only when queries actually execute against a database,
  which needs the integration suite or a deployment copy (Phase 3 group 1 is why that transition
  exists).

## Approval checkpoints (pending)

None of the following is approved by this document. Each is an evidence-dependent gate in
[the plan](python-3.14-migration.md#explicit-approval-checkpoints):

| Checkpoint | What it needs | Status |
| --- | --- | --- |
| Authoritative source revision and its installed dependency versions | Confirmation of the revision running in production, plus that environment's actual package versions | Pending — cannot be established from this repository |
| Approval of the frozen manifest as the reference | A decision that reproducing from `c258641` is authoritative for comparison purposes | Pending |
| Scenario checklist and domain-approved expected results | Per-area checklists with normal, empty/invalid and boundary cases (ticket 14); proposed in [the behavioral baseline](python-3.9-behavioral-baseline.md) | Pending — proposed, not approved |
| Floating-point tolerances and coverage floors | Approval after measuring the baseline; measured figures are in [the behavioral baseline](python-3.9-behavioral-baseline.md), and were pending proposals in the former gate specification | Pending at the time — see [the testing README](../tests/README.md) for current floors |
| Approved representative datasets and reference outcomes | Prefer public study data; use authorized private data only for gaps (tickets 20, 47) | Pending |

The integration suite cannot be included in any of this evidence in this environment: it requires
`static/study_data/...` fixtures that are absent here. That is a prerequisite gap, not a passing
result, and [the testing README](../tests/README.md) describes exactly which fixtures it needs.

## What this ticket deliberately did not change

No dependency was upgraded, downgraded or removed; `requirements.txt`, `.coveragerc` and the
application are untouched, so the deployment and development environments keep their current state.
The only repository changes are this document and its drift guard — the reference is frozen by
recording it, not by editing the code that produces it. Permanent dual-runtime support is not
established anywhere here, which [the plan](python-3.14-migration.md) states as out of scope.
