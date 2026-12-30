"""Run isolated unittest suites and combine their coverage."""

import argparse
import ast
from collections import namedtuple
import json
import os
from pathlib import Path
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
# Overall unit-test coverage floors. Integration and combined runs use different data.
GATES_PATH = ROOT / 'tests' / 'gates.json'
COVERAGE_METRICS = ('line_percent', 'branch_percent')


def load_coverage_floors():
    try:
        floors = json.loads(GATES_PATH.read_text(encoding='utf-8'))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as error:
        raise ValueError(f'Cannot read coverage floors from {GATES_PATH}: {error}') from error
    if not isinstance(floors, dict) or set(floors) != set(COVERAGE_METRICS):
        raise ValueError(f'Coverage floors must contain exactly {", ".join(COVERAGE_METRICS)}')
    for metric, value in floors.items():
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not 0 < value <= 100:
            raise ValueError(f'Coverage floor {metric} must be a percentage in (0, 100], got {value!r}')
    return floors


def coverage_floor_failures(floors, metrics):
    failures = []
    for metric, floor in floors.items():
        measured = metrics.get(metric)
        if measured is None:
            failures.append(f'{metric} was not measured')
        elif measured < floor:
            failures.append(f'{metric} measured {measured:.1f} is below the floor of {floor:.1f}')
    return failures


def generate_coverage(data_dir, output):
    """Write the HTML, XML and JSON reports and return overall and scoped coverage figures.

    Measurement is unchanged: every module .coveragerc names is still measured and written to
    the artifacts. The registry-scoped view is an additional, clearly labelled computation over
    the same data, so a denominator change can never be read as newly exercised behavior.
    """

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

    if report_coverage is None and coverage_error is None:
        coverage_error = 'Coverage report was not produced'
        print(f'ERROR generating coverage: {coverage_error}', file=sys.stderr)

    coverage_gate = None
    if scope == 'unit':
        coverage_gate = {'floors': None, 'error': None, 'failures': []}
        try:
            floors = load_coverage_floors()
        except ValueError as error:
            coverage_gate['error'] = str(error)
            print(f'ERROR loading coverage floors: {error}', file=sys.stderr)
        else:
            coverage_gate['floors'] = floors
            if report_coverage is not None:
                print('\nUnit coverage floors: ' +
                      ', '.join(f'{metric} {value:.1f}%' for metric, value in floors.items()))
                coverage_gate['failures'] = coverage_floor_failures(floors, report_coverage.get('overall', {}))
                for failure in coverage_gate['failures']:
                    print(f'COVERAGE FLOOR FAILED: {failure}', file=sys.stderr)

    success = (all(record['success'] for record in records) and coverage_error is None
               and (coverage_gate is None or
                    (coverage_gate['error'] is None and not coverage_gate['failures'])))
    summary = {
        'success': success, 'suites': records, 'coverage_error': coverage_error,
        'tests': sum(record.get('tests', 0) for record in records),
        'skipped': sum(record.get('skipped', 0) for record in records),
        # Scoped to this run's categories only; a unit-only run never borrows integration data.
        'report_coverage': report_coverage,
        'coverage_gate': coverage_gate,
    }
    (output / 'summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    for record in records:
        print(f"{'PASS' if record['success'] else 'FAIL'}: {record['suite']}")
    print(f"\n{'PASS' if success else 'FAIL'}: {summary['tests']} tests, "
          f"{summary['skipped']} skipped; reports: {output}")
    return 0 if success else 1


if __name__ == '__main__':
    raise SystemExit(main())
