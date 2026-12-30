# Python 3.14 migration and regression-test buildout

**Historical plan:** the phases, proposed approvals and future-tense instructions
below describe the original migration and are not current setup or rollout instructions.
Python 3.14 is now the default; see [the testing README](../tests/README.md) for
current setup, CI and release validation. Deployment and service-backed validation
remain separate work. The one-off comparison assets are available in Git at revision
`d15cb75`, subject to the
provenance and external-data limitations documented in [the testing README](../tests/README.md).

## Status and objective

The original plan proposed replacing Python 3.9 with Python 3.14, temporarily
retaining the known-working deployment and environment for reference and rollback.
Permanent support for both runtimes was not its objective.

Preserve public endpoint contracts and scientific results. Intentional behavior,
schema, or scientific-data changes require separate approval and must not be
bundled into dependency upgrades.

The existing commands and reports are documented in [the testing README](../tests/README.md).
No new tests, dependency upgrades, or deployment changes were made to establish
this plan.

## Scope and terminology

- **Self-contained regression tests** are reproducible without production data,
  credentials, or external services. They may exercise real Flask requests and
  in-memory SQLite databases. The existing `unit` command/directory names remain.
- **Integration tests** require provisioned study data or external services.
  Their initialization and results stay separate from the self-contained suites.
- **Behavioral baseline** means explicitly accepted reference outcomes, not an
  automatic snapshot of every existing output.
- A **registered report** is in the active report catalogue. Only implementation
  modules named under `reports` in [reports.json](../api/reports/reports.json)
  require new report coverage, together with shared helpers needed to exercise
  them. The registry, not a duplicated name list, determines this scope.

Do not expand the legacy [test_runner.py](../tests/test_runner.py) or its standalone
report definitions. Unregistered report implementations are outside this test
buildout; this does not authorize removing their endpoints or dependencies.
Current coverage still counts those implementations. Any future denominator
change must be distinguished from an increase in exercised behavior.

## Phase 1: Establish an authoritative Python 3.9 reference

1. Identify the known-working deployment's source revision and actual dependency
   versions. Do not assume the development environment or requirements manifest
   is automatically authoritative.
2. Reconcile differences between the deployment, development environment, and
   [requirements.txt](../requirements.txt). Record intentional differences.
3. Freeze a reproducible source/dependency reference and establish that it
   reproduces the accepted working behavior.
4. Capture the warning baseline. Identify relevant existing deprecations and any
   temporary exceptions with their reason and removal condition.
5. Establish approved representative development datasets and reference outputs.
   Prefer public data; use authorized private data only for gaps. Validate that
   the outputs are suitable references before accepting them.

Do not change the working Python 3.9 environment in place to create the new runtime.

## Phase 2: Build the critical behavioral safety net

### Priority areas

| Area | Evidence to establish |
| --- | --- |
| Authentication | Accepted and rejected credentials/tokens, refresh behavior, expected status and response contracts. |
| Sample/sequence filtering | Actual query membership, combinations of selectors, empty/invalid inputs, and applicable boundary behavior. |
| Genotypes | Actual allele/genotype assembly and scientific fields, rather than mocked computation results. |
| API v1 metadata | Successful nested metadata construction, required/default fields, serialization, and validation failures. |
| QTL/refbook | Project/source selection, counts, ordering where specified, threshold classifications, and result payloads. |
| Affected database builders | Tiny filesystem input trees producing the expected schema and selected stored records. |
| Registered reports | Registry-declared formats/parameters and meaningful output content, using the actual relevant report logic. |

Use isolated synthetic fixtures and real schemas/queries. Avoid shared sessions,
caches, or fixture state that makes results order-dependent. Mock external
boundaries, not filtering, genotype assembly, or other computations under test.
External scientific-program execution requires genuine integration evidence;
a mocked executable does not establish that a real pipeline works.

Derive expected results manually from small, understandable cases and accepted
domain rules. If current behavior disagrees, classify it as a pre-existing defect,
an undocumented/ambiguous contract, or an incorrect expectation. Resolve that
classification before accepting the case as a migration gate. In particular,
review ambiguous multi-sample subject behavior rather than inventing a new
genotype-merging contract during the migration.

### Equality and numerical policy

Compare public fields, allele/genotype calls, filter membership, counts, nulls, and
documented ordering exactly. Apply numerical tolerances only to explicitly
identified floating-point calculations.

Choose and approve tolerances from the concrete calculations and accepted 3.9
reference before migration comparisons. Do not widen them merely to make a failing
comparison pass. A changed significance flag, threshold classification, selected
allele, or filtered membership remains a blocker even if the numerical difference
is small.

### Baseline completion gate

Each prioritized area needs an approved scenario checklist with normal behavior,
relevant empty/invalid cases, and decision boundaries. Inspect missed core
branches and publish line/branch coverage, but do not equate a headline percentage
with scientific or contract correctness.

Approve any numerical coverage floors after measuring this baseline and before
beginning migration. Keep self-contained-only and combined coverage distinct.

## Phase 3: Migrate dependencies in controlled steps

1. Use a temporary SQLAlchemy 1.4 transition on Python 3.9 to expose deprecated
   query/execution APIs and validate adapted transaction behavior.
2. Finish with a supported SQLAlchemy 2.x stack for Python 3.14. The intermediate
   version is not an additional permanent deployment target.
3. Create a clean Python 3.14 environment with mutually compatible, supported
   dependency versions. Do not perform an indiscriminate blanket upgrade.
4. Upgrade in reviewable groups: web/authentication, database, numerical/model
   libraries, and background processing. Dependencies between groups may require
   coordinated changes; record those explicitly.
5. Run the agreed behavioral scenarios after each group and compare against the
   accepted reference. Keep intentional behavior changes separate.
6. Capture warnings and block new relevant deprecations in changed critical paths.
   Do not turn every unrelated legacy warning into a failure or expand the task
   into general cleanup.

Step 1 was carried out against a separate, reviewed environment; the bridge's
exact dependency set, its measurements and what it deferred are documented in
[the SQLAlchemy 1.4 transition](sqlalchemy-1.4-transition.md). That document is a
record of measurements, not an approval, and it left every pin in this repository
untouched.

The version-compatibility review for step 2 — which web/authentication/database
versions can move together, what was measured on the intermediate stack, and the
inventories deferred to the group migrations — is documented in [the web /
authentication / database stack compatibility review](web-auth-db-compatibility.md).
That document is likewise a record of measurements, not an approval.

The version-compatibility review for the numerical/model library group — which
pins can move together to Python 3.14-supported releases, what was measured on
the intermediate stack across metadata, filtering, genotype, QTL, builder and
registered-report scenarios, and the coupled constraints (receptor-utils vs
biopython) carried forward to issue #45 — is documented in [the numerical and
model library compatibility review](num-model-compatibility.md). That document
is likewise a record of measurements, not an approval.

Validate database startup and write/commit behavior on disposable development
copies. Application startup can update older schemas. Retaining an old Python
environment is not sufficient rollback protection if the new runtime changes
database contents incompatibly.

## Phase 4: CI and release evidence

Self-contained regression checks run in GitHub Actions on pushes and pull
requests. Their results do not block updates to the repository; review failures
in GitHub Actions and configure GitHub notifications as needed.

Add Python 3.14 to CI when its dependency migration and local validation are ready.
During migration, compare against the frozen Python 3.9 reference without turning
temporary dual-runtime testing into a permanent support commitment.

Release readiness additionally requires comparisons on approved representative
study data and required service integrations. Prefer public data, such as
[digby_data](https://github.com/williamdlees/digby_data), and use authorized
private data only for coverage gaps. Pin data revisions for reproducibility.
Commit only synthetic datasets. Keep private datasets and detailed private
payloads out of repository/CI artifacts; record the validation method and
non-sensitive outcome summary.

Every deployed critical capability must have an executed passing scenario.
Unavailable required integrations are unverified, not passes. Skips are acceptable
only for capabilities genuinely absent from that deployment, not merely absent
from a conveniently chosen fixture.

## Phase 5: Deployment and retirement

Validate Windows development and the actual Linux deployment stack, including
native-library installation, server/worker startup, background processing, and
production-style database access. Local test success alone is insufficient.

Stage the rollout with representative request checks and demonstrate rollback
before retiring the old deployment. Avoid intentional production schema/data
transformations in this migration; any required transformation needs a separate,
explicitly reversible plan.

Retain the old deployment until the staged rollout has exercised critical
request/background-processing paths through an agreed representative operating
cycle, release checks pass, and rollback has been demonstrated. Choose the cycle
duration from actual workload before cutover, not an arbitrary number of days.

## Explicit approval checkpoints

These are deliberately evidence-dependent, not silently assumed:

- The authoritative source/dependency reference and final dependency pins.
- The concrete scenario matrix and domain-approved expected results.
- Calculation-specific floating-point tolerances and any coverage floors.
- Approved representative datasets and their reference outcomes.
- Required deployment capabilities/integrations and their executed evidence.
- The representative operating-cycle duration and cutover/retirement criteria.

Approve each before its relevant gate. The next implementation work is reference
reconciliation and the Python 3.9 behavioral safety net, not an immediate runtime
upgrade.

The scenario checklist, the disagreements found while measuring it, the inspected
missed branches and the measured coverage baseline are documented in
[the Python 3.9 behavioral baseline](python-3.9-behavioral-baseline.md); none of that is
approved there. Proposals live in [tests/gates.json](../tests/gates.json), where only
`"approved": true` entries with an `approval` reference are enforced by the test runner.
