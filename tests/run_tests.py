"""Run isolated unittest suites and combine their coverage."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / 'tests' / 'results'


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


def generate_coverage(data_dir, output):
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
    with tempfile.TemporaryDirectory(prefix='digby-coverage-') as directory:
        data_dir = Path(directory)
        records = run_suites(suites, data_dir)
        try:
            generate_coverage(data_dir, output)
        except (CoverageException, OSError) as error:
            coverage_error = str(error)
            print(f'ERROR generating coverage: {error}', file=sys.stderr)

    success = all(record['success'] for record in records) and coverage_error is None
    summary = {
        'success': success, 'suites': records, 'coverage_error': coverage_error,
        'tests': sum(record.get('tests', 0) for record in records),
        'skipped': sum(record.get('skipped', 0) for record in records),
    }
    (output / 'summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    for record in records:
        print(f"{'PASS' if record['success'] else 'FAIL'}: {record['suite']}")
    print(f"\n{'PASS' if success else 'FAIL'}: {summary['tests']} tests, "
          f"{summary['skipped']} skipped; reports: {output}")
    return 0 if success else 1


if __name__ == '__main__':
    raise SystemExit(main())
