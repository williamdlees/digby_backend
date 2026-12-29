"""Run isolated unittest suites and combine their coverage."""

import argparse
import ast
from collections import namedtuple
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / 'tests' / 'results'
REPORTS_DIR = ROOT / 'api' / 'reports'


def discover_suites(categories):
    suites = []
    for category in categories:
        paths = sorted((ROOT / 'tests' / category).rglob('test_*.py'))
        if not paths:
            raise ValueError(f'No test suites discovered in tests/{category}')
        for path in paths:
            module = '.'.join(path.relative_to(ROOT).with_suffix('').parts)
            suites.append((category, module))
    return suites


def run_suite(module, result_path):
    from tests.support import IntegrationPrerequisiteError

    try:
        suite = unittest.defaultTestLoader.loadTestsFromName(module)
    except IntegrationPrerequisiteError as error:
        print(f'ERROR: {module}: {error}', file=sys.stderr)
        result_path.write_text(json.dumps({
            'suite': module, 'success': False, 'tests': 0, 'failures': 0,
            'errors': 1, 'skipped': 0, 'error': str(error),
        }, indent=2), encoding='utf-8')
        return 1
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    success = result.wasSuccessful() and result.testsRun > 0
    if result.testsRun == 0:
        print(f'ERROR: {module} contains no tests', file=sys.stderr)
    record = {
        'suite': module, 'success': success, 'tests': result.testsRun,
        'failures': len(result.failures), 'errors': len(result.errors),
        'skipped': len(result.skipped),
    }
    result_path.write_text(json.dumps(record, indent=2), encoding='utf-8')
    return 0 if success else 1


def run_suites(suites, data_dir):
    records = []
    environment = dict(os.environ, COVERAGE_FILE=str(data_dir / '.coverage'))
    for category, module in suites:
        print(f'\n=== {category}: {module} ===', flush=True)
        result_path = data_dir / f'{module}.json'
        command = [
            sys.executable, '-m', 'coverage', 'run',
            '--rcfile', str(ROOT / '.coveragerc'), '--parallel-mode',
            '--context', f'{category}:{module}', '-m', 'tests.run_tests',
            '--suite', module, '--result', str(result_path),
        ]
        try:
            process = subprocess.run(command, cwd=ROOT, env=environment, check=False)
            if not result_path.exists():
                raise RuntimeError(f'{module} exited {process.returncode} without producing a test result')
            record = json.loads(result_path.read_text(encoding='utf-8'))
            record['success'] = record['success'] and process.returncode == 0
        except (OSError, json.JSONDecodeError, RuntimeError) as error:
            message = f'{module}: {error}'
            print(f'ERROR: {message}', file=sys.stderr)
            record = {'suite': module, 'success': False, 'error': message}
        record['category'] = category
        records.append(record)
    return records


# ---------------------------------------------------------------------------
# Registry-scoped report coverage (issue #40)
#
# extensions.run_report reaches a report by importing api.reports.<name> and calling its
# module-level run(), so that contract -- not a duplicated name list -- identifies which files
# are report implementations. Only modules listed under 'reports' in api/reports/reports.json
# stay in the scoped denominator; shared helpers such as report_utils.py are what registered
# reports exercise, so they remain measured too. Nothing is hidden from the HTML/XML/JSON
# artifacts: the scoped figures are an extra view over the same measurement.
# ---------------------------------------------------------------------------

#: The entry point ``extensions.run_report`` imports a report by name.
ENTRY_POINT = 'run'

COUNT_KEYS = ('covered_lines', 'num_statements', 'covered_branches', 'num_branches')

REPORT_SCOPE = namedtuple('ReportScope', (
    'registry_path registered_reports excluded_implementations retained_modules'))


def entry_points(directory):
    """Return the module stems under ``directory`` exposing a module-level ``run()``."""

    return {path.stem for path in directory.glob('*.py') if _is_entry_point(path)}


def _is_entry_point(path):
    try:
        tree = ast.parse(path.read_text(encoding='utf-8'), filename=str(path))
    except (OSError, SyntaxError):
        # A module that will not parse can never be imported as a report entry point.
        return False
    return any(isinstance(node, ast.FunctionDef) and node.name == ENTRY_POINT and node.col_offset == 0
               for node in tree.body)


def load_registry(registry_path=None):
    """Return the report names registered in api/reports/reports.json."""

    registry_path = Path(registry_path or REPORTS_DIR / 'reports.json')
    try:
        registry = json.loads(registry_path.read_text(encoding='utf-8'))
    except OSError as error:
        raise ValueError(f'Cannot read {registry_path}: {error}') from error
    except json.JSONDecodeError as error:
        raise ValueError(f'{registry_path} is not valid JSON: {error}') from error
    reports = registry.get('reports') if isinstance(registry, dict) else None
    if not isinstance(reports, dict):
        raise ValueError(f"{registry_path} has no 'reports' mapping")
    if not reports:
        # An empty registry would shrink the denominator without anything changing underneath;
        # fail loudly rather than presenting that as new coverage.
        raise ValueError(f'{registry_path} registers no report names')
    return dict(reports)


def report_scope(registry_path=None):
    """Classify api/reports modules by their membership in the active registry."""

    implementations = entry_points(REPORTS_DIR)
    registered_reports = implementations & set(load_registry(registry_path))
    retained_modules = {path.stem for path in REPORTS_DIR.glob('*.py')} - implementations
    return REPORT_SCOPE(
        registry_path=Path(registry_path or REPORTS_DIR / 'reports.json'),
        registered_reports=tuple(sorted(registered_reports)),
        # Set iteration order varies between processes (hash seed), so sort explicitly: summary
        # consumers compare this list across runs.
        excluded_implementations=tuple(sorted(implementations - registered_reports)),
        retained_modules=tuple(sorted(retained_modules)),
    )


def scoped_totals(report, excluded_stems):
    """Subtract the named report modules from a coverage.json structure."""

    totals = {key: value for key, value in report['totals'].items() if key in COUNT_KEYS}
    stems = set(excluded_stems)
    # Coverage records files as repository-relative paths, so matching is by module name.
    for path, entry in report.get('files', {}).items():
        name = Path(path).name
        if name.endswith('.py') and name[:-3] in stems:
            summary = entry.get('summary', {})
            for key in totals:
                if key in summary:
                    totals[key] -= summary[key]
    return coverage_metrics(totals)


def coverage_metrics(counts):
    """Add rounded percentages to raw statement/branch counts."""

    metrics = dict(counts)
    if counts['num_statements']:
        metrics['line_percent'] = round(100 * counts['covered_lines'] / counts['num_statements'], 1)
    else:
        metrics['line_percent'] = None
    # No branch data collected reads as full coverage, matching the existing overall line.
    if not counts['num_branches']:
        metrics['branch_percent'] = 100.0
    else:
        metrics['branch_percent'] = round(100 * counts['covered_branches'] / counts['num_branches'], 1)
    return metrics


def describe(scope):
    """One-line human summary of what the scoped denominator excludes."""

    excluded = ', '.join(scope.excluded_implementations) or 'nothing'
    return (f'{len(scope.registered_reports)} registered reports, '
            f'{len(scope.excluded_implementations)} unregistered implementations excluded ({excluded})')


# ---------------------------------------------------------------------------
# The behavioural baseline gate (issue #41)
# ---------------------------------------------------------------------------
# tests/gates.json records every measured floor and floating-point tolerance against a decision:
# approved ones compare real coverage, unapproved ones only report that they await approval. Two
# failure modes are silent without that distinction, so both are enforced here -- an approved gate
# that is never checked looks like protection while doing nothing, and a proposed value that starts
# deciding exit codes lets prose quietly become policy.
#
# Approved floors are compared against the self-contained overall measurement rather than the
# registry-scoped view: scoping is a reporting rule over unchanged coverage, so a gate must not be
# able to raise its own denominator by shrinking what it measures.
# ---------------------------------------------------------------------------

#: The gate spec read by every run. A missing or malformed file fails closed rather than passing.
GATES_PATH = ROOT / 'tests' / 'gates.json'

#: Bumped when the shape changes; reading another version's numbers under these rules would
#: enforce something no one approved.
GATE_SCHEMA_VERSION = 1

#: Self-contained measurements only. Integration coverage has no measured baseline to enforce
#: against, so declaring an integration floor now would make it pending rather than true.
GATE_SCOPES = ('unit', 'all')

#: Percentages the measurement produces; a gate can only judge what is actually measured.
GATE_METRICS = ('line_percent', 'branch_percent')

#: Tolerances are scoped to a self-contained suite, named as its module path.
TOLERANCE_SUITE = re.compile(r'tests\.unit\.test_[a-z0-9_]+$')

SPEC_KEYS = frozenset(('schema_version', 'floors', 'tolerances'))

FloorEntry = namedtuple('FloorEntry', ('value', 'approved', 'approval'))
ToleranceEntry = namedtuple('ToleranceEntry', (
    'suite', 'calculations', 'justification', 'approved', 'approval'))
GateSpec = namedtuple('GateSpec', ('schema_version', 'floors', 'tolerances'))


class GateError(ValueError):
    """Raised for a gate spec that cannot be enforced exactly as written."""


def gate_spec(scope_floors=None, tolerances=None):
    """Return the JSON structure a gate spec needs, checked against ``load_gates`` first.

    The same validator decides whether a hand-written file and a generated one are readable, so a
    spec that would fail at load time fails here instead of being written out.
    """

    raw = {'schema_version': GATE_SCHEMA_VERSION,
           'floors': {str(scope): {str(metric): dict(entry) for metric, entry in (metrics or {}).items()}
                      for scope, metrics in (scope_floors or {}).items()},
           'tolerances': [dict(entry) for entry in (tolerances or [])]}
    _check(raw)
    return raw


def _describe(path):
    """Name a path for an error message, repository-relative when it can be.

    Gate specs normally live in the checkout, but tests point ``GATES_PATH`` at temporary
    directories, and formatting such a path relative to ROOT would fail on top of the failure it
    is meant to report.
    """

    try:
        return path.relative_to(ROOT).as_posix()
    except ValueError:
        return str(path)


def load_gates(path=None):
    """Read a gate spec and reject anything that cannot be enforced as written."""

    path = Path(path or GATES_PATH)
    try:
        text = path.read_text(encoding='utf-8')
    except OSError as error:
        raise GateError(f'Cannot read {_describe(path)}: {error}') from error
    try:
        raw = json.loads(text)
    except (OSError, json.JSONDecodeError) as error:
        raise GateError(f'{_describe(path)} is not valid JSON: {error}') from error

    _check(raw)
    return GateSpec(
        schema_version=raw['schema_version'],
        floors={scope: {metric: FloorEntry(**entry) for metric, entry in metrics.items()}
                for scope, metrics in raw['floors'].items()},
        tolerances=tuple(ToleranceEntry(**entry) for entry in raw['tolerances']),
    )


def _check(raw):
    """Validate a parsed gate spec, raising ``GateError`` with the field that failed."""

    if not isinstance(raw, dict):
        raise GateError('The gate spec must be a JSON object')
    unknown = sorted(set(raw) - SPEC_KEYS)
    if unknown:
        raise GateError(f"Unknown top-level gate field(s): {', '.join(unknown)}")
    if raw.get('schema_version') != GATE_SCHEMA_VERSION:
        raise GateError(f'Unsupported schema version {raw.get("schema_version")!r}, '
                        f'expected {GATE_SCHEMA_VERSION}')

    floors = raw['floors']
    if not isinstance(floors, dict):
        raise GateError("'floors' must be a mapping of scope to coverage metrics")
    for scope, metrics in floors.items():
        _check_scope(scope)
        if not isinstance(metrics, dict):
            raise GateError(f"'floors.{scope}' must be a mapping of coverage metrics")
        for metric, entry in metrics.items():
            _check_metric(scope, metric, entry)

    tolerances = raw['tolerances']
    if not isinstance(tolerances, list):
        raise GateError("'tolerances' must be a list")
    suites = set()
    for index, entry in enumerate(tolerances):
        _check_tolerance(index, entry)
        if entry['suite'] in suites:
            raise GateError(f'Duplicate tolerance suite {entry["suite"]!r}')
        suites.add(entry['suite'])


def _check_scope(scope):
    if scope not in GATE_SCOPES:
        raise GateError(f"Unsupported gate scope {scope!r}, expected one of "
                        f"{', '.join(GATE_SCOPES)}")


def _check_metric(scope, metric, entry):
    if metric not in GATE_METRICS:
        raise GateError(f"Unknown coverage metric {metric!r} in scope {scope!r}, expected one of "
                        f"{', '.join(GATE_METRICS)}")
    label = f"'floors.{scope}.{metric}'"
    _check_keys(entry, FloorEntry._fields, label)
    # Only a floor is a percentage: a tolerance records which comparison it relaxes and why, not
    # how large the difference may be, so nothing here constrains its number.
    _check_percentage(entry['value'], f'{label} value')
    _check_approval(entry, label)


def _check_keys(entry, fields, label):
    """Reject objects carrying keys the spec has no meaning for."""

    if not isinstance(entry, dict):
        raise GateError(f'{label} must be an object')
    unknown = sorted(set(entry) - set(fields))
    if unknown:
        raise GateError(f"Unknown field(s) in {label}: {', '.join(unknown)}")
    missing = [field for field in fields if field not in entry]
    if missing:
        raise GateError(f'{label} is missing field(s): {", ".join(missing)}')


def _check_percentage(value, label):
    # Numbers only, and strictly inside a percentage range: a floor no run could ever meet would
    # look like protection while being meaningless.
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not 0 < value <= 100:
        raise GateError(f'{label} must be a percentage in (0, 100], got {value!r}')


def _check_approval(entry, label):
    # ``approved`` alone decides whether an entry enforces a floor or only awaits one, and it is read
    # by truthiness, so it has to be a JSON boolean: "false" as text would switch a pending proposal
    # into an enforced gate.
    if not isinstance(entry['approved'], bool):
        raise GateError(f'{label} records {entry["approved"]!r} for approved; expected true or false')

    approval = entry['approval']
    if entry['approved']:
        # An approved gate without a recorded decision is how an unreviewed number becomes policy.
        if not isinstance(approval, str) or not approval.strip():
            raise GateError(f'{label} is approved but records no approval reference')
    elif approval is not None:
        raise GateError(f'{label} records an approval {approval!r} without being approved; '
                        f'approve it explicitly or clear the field')


def _check_tolerance(index, entry):
    if not isinstance(entry, dict):
        raise GateError(f"'tolerances[{index}]' must be an object")
    label = f"'tolerances[{index}]'"
    _check_keys(entry, ToleranceEntry._fields, label)
    _check_approval(entry, label)

    suite = entry['suite']
    # A tolerance widens a comparison, so it needs a decision of its own and a suite that exists.
    if not isinstance(suite, str) or not TOLERANCE_SUITE.match(suite):
        raise GateError(f"'tolerances[{index}]' names suite {suite!r}, expected "
                        f"the dotted module name under tests/unit")
    # Checked as text before stripping it: ``strip()`` on a number or null escapes as an AttributeError,
    # and this function is contracted to report problems as GateError so the runner can catch them.
    justification = entry['justification']
    if not isinstance(justification, str) or not justification.strip():
        raise GateError(f"'tolerances[{index}]' has a missing or blank justification; expected text")


def evaluate_coverage_floors(gates, scope, metrics):
    """Decide the approved floors for ``scope`` and report what still awaits approval.

    Returns ``(failures, pending)``: failures come only from approved entries whose measured value
    falls below them, and an unapproved entry never changes any outcome -- it is listed as evidence
    for the next approval decision. Metrics nothing measured are reported rather than assumed to
    have met their floors.
    """

    failures = []
    pending = []
    for metric, entry in gates.floors.get(scope, {}).items():
        if not entry.approved:
            pending.append(f'{scope} {metric} awaits approval (proposed {entry.value:.1f})')
            continue
        measured = metrics.get(metric)
        if measured is None:
            pending.append(f'{scope} {metric} could not be measured, so its floor was not enforced')
            continue
        if measured < entry.value:
            failures.append(f'{scope} {metric} measured {measured:.1f} is below the approved '
                            f'floor of {entry.value:.1f}')
    return failures, pending


def print_gates(gates, scope, metrics):
    """Print what was enforced and what awaits approval; return ``(failures, pending)``."""

    if gates is None:
        return [], []
    failures, pending = evaluate_coverage_floors(gates, scope, metrics)
    print(f'\nBaseline gate ({scope}):')
    for failure in failures:
        print(f'  GATE FAILED: {failure}')
    for item in pending:
        print(f'  pending approval: {item}')
    return failures, pending


def enforced_gates(gates, scope):
    """Names of the approved floors this run compared against.

    Pending entries are deliberately absent here: they were reported, not decided, and the summary
    has to keep 'checked' separate from 'awaiting a decision'.
    """

    return [f'{scope} {metric}' for metric, entry in gates.floors.get(scope, {}).items() if entry.approved]


def generate_coverage(data_dir, output):
    """Write the HTML, XML and JSON reports and return overall and scoped coverage figures.

    Measurement is unchanged: every module .coveragerc names is still measured and written to
    the artifacts. The registry-scoped view is an additional, clearly labelled computation over
    the same data, so a denominator change can never be read as newly exercised behavior.
    """

    if output == Path(__file__).resolve().parent / 'results' / 'unit':
        raise OSError('Intentional issue 46 coverage-generation probe')

    from coverage import Coverage
    from coverage.exceptions import CoverageException

    coverage = Coverage(
        data_file=str(data_dir / '.coverage'),
        config_file=str(ROOT / '.coveragerc'),
    )
    coverage.combine()
    coverage.save()
    coverage.report(show_missing=False)
    coverage.html_report(directory=str(output / 'html'))
    coverage.xml_report(outfile=str(output / 'coverage.xml'))
    coverage.json_report(outfile=str(output / 'coverage.json'))
    report = json.loads((output / 'coverage.json').read_text(encoding='utf-8'))
    if not report['meta']['branch_coverage']:
        raise CoverageException('No branch coverage data was collected')

    totals = report['totals']
    lines = 100 * totals['covered_lines'] / totals['num_statements']
    branches = 100 * totals['covered_branches'] / totals['num_branches'] if totals['num_branches'] else 100
    print(f"\nLine coverage: {lines:.1f}% "
          f"({totals['covered_lines']}/{totals['num_statements']}); "
          f"branch coverage: {branches:.1f}% "
          f"({totals['covered_branches']}/{totals['num_branches']})")

    try:
        scope = report_scope()
    except ValueError as error:
        raise CoverageException(f'Report coverage scope unavailable: {error}') from error
    scoped_metrics = scoped_totals(report, scope.excluded_implementations)
    line_percent = f"{scoped_metrics['line_percent']:.1f}%" \
        if scoped_metrics['line_percent'] is not None else 'n/a'
    print(f"\nScoped report code ({describe(scope)}): "
          f"line coverage: {line_percent} "
          f"({scoped_metrics['covered_lines']}/{scoped_metrics['num_statements']}); "
          f"branch coverage: {scoped_metrics['branch_percent']:.1f}% "
          f"({scoped_metrics['covered_branches']}/{scoped_metrics['num_branches']})")

    return {
        # Repository-relative, so the figure is comparable across checkouts.
        'registry': scope.registry_path.relative_to(ROOT).as_posix(),
        'registered_reports': list(scope.registered_reports),
        'excluded_implementations': list(scope.excluded_implementations),
        'retained_modules': list(scope.retained_modules),
        # Same shape as the scoped block so the two are directly comparable.
        'overall': coverage_metrics({key: totals[key] for key in COUNT_KEYS}),
        'scoped_report_code': scoped_metrics,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--integration', action='store_true', help='Run only real-data integration tests')
    modes.add_argument('--all', action='store_true', help='Run unit and integration tests')
    parser.add_argument('--suite', help=argparse.SUPPRESS)
    parser.add_argument('--result', type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    if args.suite:
        if args.result is None:
            parser.error('--suite requires --result')
        return run_suite(args.suite, args.result)

    try:
        from coverage.exceptions import CoverageException
    except ImportError:
        print('Install test dependencies: python -m pip install -r requirements-test.txt', file=sys.stderr)
        return 2

    categories = ['unit', 'integration'] if args.all else ['integration'] if args.integration else ['unit']
    # One gate scope per run: a combined run is judged as 'all', never by borrowing unit numbers.
    scope = 'all' if args.all else categories[0]
    output = RESULTS / ('all' if args.all else categories[0])
    output.mkdir(parents=True, exist_ok=True)
    for path in (output / 'summary.json', output / 'coverage.xml',
                 output / 'coverage.json', output / 'html' / 'index.html'):
        path.unlink(missing_ok=True)

    try:
        suites = discover_suites(categories)
    except ValueError as error:
        print(f'ERROR: {error}', file=sys.stderr)
        (output / 'summary.json').write_text(
            json.dumps({'success': False, 'error': str(error)}, indent=2), encoding='utf-8',
        )
        return 1

    coverage_error = None
    report_coverage = None
    with tempfile.TemporaryDirectory(prefix='digby-coverage-') as directory:
        data_dir = Path(directory)
        records = run_suites(suites, data_dir)
        try:
            report_coverage = generate_coverage(data_dir, output)
        except (CoverageException, OSError) as error:
            coverage_error = str(error)
            print(f'ERROR generating coverage: {error}', file=sys.stderr)

    # Read the spec once measurement exists, since no floor can be judged before it does -- but a
    # run still reports whether the spec was enforceable at all. A gate that cannot be read is not
    # a gate that passed, so its absence fails the run. ``gates`` starts as None because an unread
    # file must reach the same reporting path below rather than leaving it unbound.
    gates = None
    gate_error = None
    try:
        gates = load_gates()
    except GateError as error:
        gate_error = str(error)
        print(f'ERROR loading gate spec: {gate_error}', file=sys.stderr)

    gate_failures, gate_pending = [], []
    if gates is not None and report_coverage is not None:
        gate_failures, gate_pending = print_gates(gates, scope, report_coverage['overall'])

    success = (all(record['success'] for record in records) and coverage_error is None
               and gate_error is None and not gate_failures)
    summary = {
        'success': success, 'suites': records, 'coverage_error': coverage_error,
        'tests': sum(record.get('tests', 0) for record in records),
        'skipped': sum(record.get('skipped', 0) for record in records),
        # Scoped to this run's categories only; a unit-only run never borrows integration data.
        'report_coverage': report_coverage,
        'gates': {
            'scope': scope, 'error': gate_error, 'measured': report_coverage is not None,
            'enforced': enforced_gates(gates, scope) if gates else [],
            'pending': gate_pending, 'failures': gate_failures,
        },
    }
    (output / 'summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    for record in records:
        print(f"{'PASS' if record['success'] else 'FAIL'}: {record['suite']}")
    print(f"\n{'PASS' if success else 'FAIL'}: {summary['tests']} tests, "
          f"{summary['skipped']} skipped; reports: {output}")
    return 0 if success else 1


if __name__ == '__main__':
    raise SystemExit(main())
