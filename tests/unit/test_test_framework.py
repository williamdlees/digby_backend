from contextlib import redirect_stderr, redirect_stdout
import io
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import Mock, patch

from tests import run_tests
from tests.support import load_app

backend = load_app()


class TestFrameworkTests(unittest.TestCase):
    def setUp(self):
        for redirect in (redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO())):
            redirect.__enter__()
            self.addCleanup(redirect.__exit__, None, None, None)

    def test_failure_does_not_prevent_remaining_suites_from_running(self):
        with tempfile.TemporaryDirectory() as directory:
            data = Path(directory)
            calls = []

            def execute(command, **kwargs):
                module = command[command.index('--suite') + 1]
                result = Path(command[command.index('--result') + 1])
                success = module.endswith('second')
                calls.append(module)
                result.write_text(json.dumps({
                    'suite': module, 'success': success, 'tests': 1, 'skipped': 0,
                }), encoding='utf-8')
                return subprocess.CompletedProcess(command, 0 if success else 1)

            with patch.object(run_tests.subprocess, 'run', side_effect=execute):
                records = run_tests.run_suites(
                    [('unit', 'tests.first'), ('unit', 'tests.second')], data,
                )
        self.assertEqual(calls, ['tests.first', 'tests.second'])
        self.assertEqual([record['success'] for record in records], [False, True])

    def test_empty_discovery_fails_without_running_processes(self):
        with tempfile.TemporaryDirectory() as directory, \
                patch.object(run_tests, 'ROOT', Path(directory)), \
                patch.object(run_tests, 'RESULTS', Path(directory) / 'results'), \
                patch.object(run_tests.subprocess, 'run') as execute:
            self.assertEqual(run_tests.main([]), 1)
            summary = json.loads((Path(directory) / 'results' / 'unit' / 'summary.json').read_text())
        self.assertFalse(summary['success'])
        execute.assert_not_called()

    def test_coverage_failure_fails_an_otherwise_successful_run(self):
        with tempfile.TemporaryDirectory() as directory, \
                patch.object(run_tests, 'RESULTS', Path(directory)), \
                patch.object(run_tests, 'discover_suites', return_value=[('unit', 'tests.example')]), \
                patch.object(run_tests, 'run_suites', return_value=[
                    {'suite': 'tests.example', 'success': True, 'tests': 1, 'skipped': 0},
                ]), \
                patch.object(run_tests, 'generate_coverage', side_effect=OSError('report unavailable')):
            self.assertEqual(run_tests.main([]), 1)
            summary = json.loads((Path(directory) / 'unit' / 'summary.json').read_text())
        self.assertFalse(summary['success'])
        self.assertEqual(summary['coverage_error'], 'report unavailable')

    def test_no_measured_application_code_is_a_coverage_failure(self):
        from coverage.exceptions import CoverageException

        coverage = Mock()
        coverage.json_report.side_effect = lambda outfile: Path(outfile).write_text(
            json.dumps({'meta': {'branch_coverage': False}, 'totals': {}}),
            encoding='utf-8',
        )
        with tempfile.TemporaryDirectory() as directory, \
                patch('coverage.Coverage', return_value=coverage):
            with self.assertRaisesRegex(CoverageException, 'No branch coverage data'):
                run_tests.generate_coverage(Path(directory), Path(directory))

    def test_test_failure_fails_the_overall_run(self):
        with tempfile.TemporaryDirectory() as directory, \
                patch.object(run_tests, 'RESULTS', Path(directory)), \
                patch.object(run_tests, 'discover_suites', return_value=[('unit', 'tests.example')]), \
                patch.object(run_tests, 'run_suites', return_value=[
                    {'suite': 'tests.example', 'success': False, 'tests': 1, 'skipped': 0},
                ]), \
                patch.object(run_tests, 'generate_coverage', return_value=None), \
                redirect_stdout(io.StringIO()):
            self.assertEqual(run_tests.main([]), 1)
            summary = json.loads((Path(directory) / 'unit' / 'summary.json').read_text())
        self.assertFalse(summary['success'])

    def test_failed_suite_without_result_does_not_stop_the_run(self):
        with tempfile.TemporaryDirectory() as directory, \
                patch.object(run_tests.subprocess, 'run', return_value=subprocess.CompletedProcess([], 1)), \
                redirect_stderr(io.StringIO()):
            records = run_tests.run_suites(
                [('unit', 'tests.first'), ('unit', 'tests.second')], Path(directory),
            )
        self.assertEqual(len(records), 2)
        self.assertTrue(all(not record['success'] for record in records))
        self.assertIn('without producing a test result', records[0]['error'])

    def test_empty_suite_is_not_successful(self):
        with tempfile.TemporaryDirectory() as directory, \
                patch.object(unittest.defaultTestLoader, 'loadTestsFromName',
                             return_value=unittest.TestSuite()):
            result = Path(directory) / 'result.json'
            self.assertEqual(run_tests.run_suite('tests.empty', result), 1)
            self.assertFalse(json.loads(result.read_text())['success'])

    def test_missing_integration_data_fails_explicitly(self):
        from tests import support

        with tempfile.TemporaryDirectory() as directory, \
                patch.object(support, 'integration_static_path', return_value=Path(directory)):
            with self.assertRaisesRegex(RuntimeError, 'Missing integration prerequisites'):
                support.check_integration_files()

    def test_integration_prerequisite_failure_is_reported_without_traceback(self):
        from tests.support import IntegrationPrerequisiteError

        with tempfile.TemporaryDirectory() as directory, \
                patch.object(unittest.defaultTestLoader, 'loadTestsFromName',
                             side_effect=IntegrationPrerequisiteError('missing study data')), \
                redirect_stderr(io.StringIO()) as errors:
            result = Path(directory) / 'result.json'
            self.assertEqual(run_tests.run_suite('tests.integration.example', result), 1)
            record = json.loads(result.read_text())
        self.assertFalse(record['success'])
        self.assertEqual(record['error'], 'missing study data')
        self.assertNotIn('Traceback', errors.getvalue())

    def test_unit_application_does_not_use_real_databases_or_unmocked_http(self):
        import requests

        self.assertEqual(backend.vdjbase_dbs, {})
        self.assertEqual(backend.genomic_dbs, {})
        self.assertEqual(backend.madc_index, {})
        with self.assertRaisesRegex(RuntimeError, 'must mock outbound HTTP'):
            requests.get('https://example.invalid/')


class CoverageFloorTests(unittest.TestCase):
    def run_with_coverage(self, metrics, floors='{"line_percent": 50, "branch_percent": 40}', args=()):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = root / 'gates.json'
            if floors is not None:
                path.write_text(floors, encoding='utf-8')
            errors = io.StringIO()
            with patch.object(run_tests, 'RESULTS', root / 'results'), \
                    patch.object(run_tests, 'GATES_PATH', path), \
                    patch.object(run_tests, 'discover_suites', return_value=[('unit', 'tests.example')]), \
                    patch.object(run_tests, 'run_suites', return_value=[
                        {'suite': 'tests.example', 'success': True, 'tests': 1, 'skipped': 0},
                    ]), \
                    patch.object(run_tests, 'generate_coverage', return_value={'overall': metrics}), \
                    redirect_stdout(io.StringIO()), redirect_stderr(errors):
                status = run_tests.main(list(args))
            scope = 'all' if '--all' in args else 'integration' if '--integration' in args else 'unit'
            summary = json.loads((root / 'results' / scope / 'summary.json').read_text(encoding='utf-8'))
            return status, summary, errors.getvalue()

    def test_unit_floors_pass_at_the_boundary(self):
        status, summary, _ = self.run_with_coverage({'line_percent': 50, 'branch_percent': 40})
        self.assertEqual(status, 0)
        self.assertTrue(summary['success'])
        self.assertEqual(summary['coverage_gate']['failures'], [])

    def test_each_floor_fails_below_its_boundary(self):
        for metric, measured in [('line_percent', 49.9), ('branch_percent', 39.9)]:
            with self.subTest(metric=metric):
                metrics = {'line_percent': 50, 'branch_percent': 40}
                metrics[metric] = measured
                status, summary, errors = self.run_with_coverage(metrics)
                self.assertEqual(status, 1)
                self.assertFalse(summary['success'])
                self.assertIn(metric, summary['coverage_gate']['failures'][0])
                self.assertIn('COVERAGE FLOOR FAILED', errors)

    def test_missing_coverage_metric_fails(self):
        status, summary, errors = self.run_with_coverage({'line_percent': 50})
        self.assertEqual(status, 1)
        self.assertIn('branch_percent was not measured', summary['coverage_gate']['failures'])
        self.assertIn('branch_percent was not measured', errors)

    def test_missing_or_invalid_floor_file_fails_with_a_report(self):
        invalid = (None, '{ not json', '{}', '{"line_percent": 50, "branch_percent": "40"}',
                   '{"line_percent": true, "branch_percent": 40}',
                   '{"line_percent": 50, "branch_percent": 101}',
                   '{"line_percent": 50, "branch_percent": 40, "approved": false}')
        for floors in invalid:
            with self.subTest(floors=floors):
                status, summary, errors = self.run_with_coverage(
                    {'line_percent': 50, 'branch_percent': 40}, floors=floors)
                self.assertEqual(status, 1)
                self.assertTrue(summary['coverage_gate']['error'])
                self.assertIn('ERROR loading coverage floors', errors)

    def test_other_scopes_do_not_apply_unit_floors(self):
        for args in (('--integration',), ('--all',)):
            with self.subTest(args=args):
                status, summary, _ = self.run_with_coverage(
                    {'line_percent': 1, 'branch_percent': 1}, floors=None, args=args)
                self.assertEqual(status, 0)
                self.assertIsNone(summary['coverage_gate'])
