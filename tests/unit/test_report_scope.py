"""Registry-scoped report coverage (issue #40).

api/reports/reports.json, not a duplicated name list, decides which report implementations are
in scope. Unregistered implementations leave the scoped denominator only; shared helpers and
non-report application areas stay in it, and no module is hidden from the emitted artifacts.
"""

import io
from contextlib import redirect_stdout
import json
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import Mock, patch

from tests import run_tests


REPORT_MODULE = ('def run(fmt, species, genomic_datasets, genomic_samples,\n'
                 '                         rep_datasets, rep_samples, params):\n'
                 '    return fmt\n')

COUNT_KEYS = ('covered_lines', 'num_statements', 'covered_branches', 'num_branches')


class ReportDirectoryFixture(unittest.TestCase):
    """A synthetic api/reports tree: one registered module, one unregistered, plus a helper."""

    def setUp(self):
        self.directory = Path(tempfile.mkdtemp(prefix='report-scope-'))
        self.addCleanup(shutil.rmtree, str(self.directory))
        (self.directory / 'registered_report.py').write_text(REPORT_MODULE, encoding='utf-8')
        (self.directory / 'legacy_report.py').write_text(REPORT_MODULE, encoding='utf-8')
        (self.directory / 'report_utils.py').write_text(
            'def output_path(name):\n    return name\n', encoding='utf-8',
        )
        patcher = patch.object(run_tests, 'REPORTS_DIR', self.directory)
        patcher.start()
        self.addCleanup(patcher.stop)

    def write_registry(self, report_names=()):
        path = self.registry_path()
        path.write_text(json.dumps({
            'reports': {name: {'title': name.replace('_', ' ').title(), 'format': ['xls']}
                        for name in report_names},
        }), encoding='utf-8')
        return path

    def registry_path(self):
        return self.directory / 'reports.json'


class EntryPointsTests(ReportDirectoryFixture):
    def test_entry_points_are_structural_not_name_based(self):
        # Only a module exposing the module-level run() that extensions.run_report imports by
        # name is a report implementation.
        stems = run_tests.entry_points(self.directory)
        self.assertIn('registered_report', stems)
        self.assertIn('legacy_report', stems)
        self.assertNotIn('report_utils', stems)

    def test_nested_definitions_are_not_entry_points(self):
        (self.directory / 'nested.py').write_text(
            'class Reporter:\n'
            '    def run(self):\n'
            '        return 1\n', encoding='utf-8',
        )
        self.assertNotIn('nested', run_tests.entry_points(self.directory))

    def test_indented_module_level_function_is_not_an_entry_point(self):
        (self.directory / 'indented.py').write_text(
            'if True:\n'
            '    def run():\n'
            '        return 1\n', encoding='utf-8',
        )
        self.assertNotIn('indented', run_tests.entry_points(self.directory))


class RegistryTests(ReportDirectoryFixture):
    def test_registry_keys_map_to_module_stems(self):
        self.assertEqual(sorted(run_tests.load_registry(self.write_registry(['registered_report', 'legacy_report']))),
                         ['legacy_report', 'registered_report'])

    def test_malformed_registry_is_rejected(self):
        for payload in ({'nope': 1}, {'reports': []}, '{{'):
            path = self.registry_path()
            path.write_text(json.dumps(payload) if isinstance(payload, dict) else payload, encoding='utf-8')
            with self.assertRaises(ValueError):
                run_tests.load_registry(path)

    def test_empty_registry_is_rejected_rather_than_silently_zeroing_the_scope(self):
        # An empty registry would shrink the denominator without anything changing underneath.
        with self.assertRaisesRegex(ValueError, 'no report names'):
            run_tests.load_registry(self.write_registry([]))


class ReportScopeTests(ReportDirectoryFixture):
    def setUp(self):
        super().setUp()
        # Baseline registry: only registered_report is listed.
        self.write_registry(['registered_report'])

    def scope(self, registry_path=None):
        return run_tests.report_scope(registry_path=registry_path or self.registry_path())

    def test_unregistered_implementations_are_excluded_and_helpers_retained(self):
        scope = self.scope()
        self.assertEqual(scope.registered_reports, ('registered_report',))
        self.assertEqual(scope.excluded_implementations, ('legacy_report',))
        # Shared helpers exercised by registered reports stay in the scoped denominator.
        self.assertIn('report_utils', scope.retained_modules)

    def test_registry_change_moves_a_module_in_and_out_of_scope(self):
        self.assertEqual(self.scope().excluded_implementations, ('legacy_report',))

        # Registering the legacy module promotes it into scope...
        self.write_registry(['registered_report', 'legacy_report'])
        promoted = self.scope()
        self.assertEqual(promoted.excluded_implementations, ())
        self.assertIn('legacy_report', promoted.registered_reports)

        # ...and de-registering it puts it back.
        self.write_registry(['registered_report'])
        self.assertIn('legacy_report', self.scope().excluded_implementations)

    def test_registry_key_without_a_module_is_ignored(self):
        scope = self.scope(registry_path=self.write_registry(['registered_report', 'does_not_exist']))
        self.assertNotIn('does_not_exist', scope.registered_reports)
        self.assertNotIn('does_not_exist', scope.excluded_implementations)

    def test_exclusions_are_deterministically_sorted(self):
        # Sorting a set difference matters across runs: string hashes are seed-randomised, so
        # unsorted tuple construction would emit the same names in different orders.
        scope = self.scope()
        self.assertEqual(scope.excluded_implementations, tuple(sorted(scope.excluded_implementations)))

    def test_default_scope_reads_the_repository_registry(self):
        with patch.object(run_tests, 'REPORTS_DIR', run_tests.ROOT / 'api' / 'reports'):
            scope = run_tests.report_scope()
        self.assertIn('sequence_search', scope.registered_reports)
        self.assertTrue(scope.excluded_implementations)


class ScopedTotalsTests(unittest.TestCase):
    """Scoped denominators subtract the excluded modules and nothing else."""

    @staticmethod
    def report(files):
        entries = {f'api/reports/{name}.py': {'summary': dict(summary)} for name, summary in files.items()}
        return {
            'files': entries,
            'totals': {key: sum(value[key] for value in files.values()) for key in COUNT_KEYS},
        }

    def test_excluded_statements_and_branches_are_subtracted(self):
        files = {
            'registered_report': {'covered_lines': 3, 'num_statements': 4,
                                  'covered_branches': 1, 'num_branches': 2},
            'legacy_report': {'covered_lines': 0, 'num_statements': 10,
                              'covered_branches': 0, 'num_branches': 5},
            'report_utils': {'covered_lines': 1, 'num_statements': 2,
                             'covered_branches': 0, 'num_branches': 1},
        }
        scoped = run_tests.scoped_totals(self.report(files), ('legacy_report',))

        self.assertEqual(scoped['covered_lines'], 4)
        self.assertEqual(scoped['num_statements'], 6)
        self.assertEqual(scoped['covered_branches'], 1)
        self.assertEqual(scoped['num_branches'], 3)
        self.assertAlmostEqual(scoped['line_percent'], 66.7, places=1)
        self.assertAlmostEqual(scoped['branch_percent'], 33.3, places=1)

    def test_totals_without_exclusions_match_the_overall_report(self):
        files = {
            'registered_report': {'covered_lines': 2, 'num_statements': 3,
                                  'covered_branches': 0, 'num_branches': 1},
            'report_utils': {'covered_lines': 5, 'num_statements': 7,
                             'covered_branches': 2, 'num_branches': 4},
        }
        report = self.report(files)
        self.assertEqual(run_tests.scoped_totals(report, ()), run_tests.coverage_metrics(report['totals']))

    def test_missing_excluded_module_does_not_corrupt_totals(self):
        files = {'registered_report': {'covered_lines': 1, 'num_statements': 2,
                                       'covered_branches': 0, 'num_branches': 0}}
        report = self.report(files)
        self.assertEqual(run_tests.scoped_totals(report, ('legacy_report',)),
                         run_tests.coverage_metrics(report['totals']))

    def test_unmeasured_branches_are_reported_like_the_overall_line(self):
        # No branch data collected reads as full coverage, matching the existing overall line.
        files = {'registered_report': {'covered_lines': 1, 'num_statements': 1,
                                       'covered_branches': 0, 'num_branches': 0}}
        self.assertEqual(run_tests.scoped_totals(self.report(files), ())['branch_percent'], 100.0)

    def test_zero_statement_modules_have_no_line_percent(self):
        metrics = run_tests.coverage_metrics({'covered_lines': 0, 'num_statements': 0,
                                              'covered_branches': 0, 'num_branches': 0})
        self.assertIsNone(metrics['line_percent'])


class RunnerReportTests(unittest.TestCase):
    """main() still emits summary, JSON, XML and HTML reports; the scoped view is now explicit."""

    @staticmethod
    def payload(files):
        return {
            'meta': {'branch_coverage': True},
            'totals': {key: sum(value[key] for value in files.values()) for key in COUNT_KEYS},
            'files': {f'api/reports/{name}.py': {'summary': dict(summary)}
                      for name, summary in files.items()},
        }

    def test_summary_records_the_scoped_denominator_change(self):
        # sequence_search is registered and allele_appearance is not, per api/reports/reports.json.
        files = {
            'sequence_search': {'covered_lines': 2, 'num_statements': 3,
                                'covered_branches': 1, 'num_branches': 2},
            'allele_appearance': {'covered_lines': 0, 'num_statements': 5,
                                  'covered_branches': 0, 'num_branches': 3},
        }
        stub = Mock()
        stub.json_report.side_effect = lambda outfile: Path(outfile).write_text(
            json.dumps(self.payload(files)), encoding='utf-8',
        )

        with tempfile.TemporaryDirectory() as directory, \
                patch('coverage.Coverage', return_value=stub), \
                patch.object(run_tests, 'RESULTS', Path(directory)), \
                patch.object(run_tests, 'load_coverage_floors',
                             return_value={'line_percent': 20, 'branch_percent': 10}), \
                patch.object(run_tests, 'discover_suites', return_value=[('unit', 'tests.example')]), \
                patch.object(run_tests, 'run_suites', return_value=[
                    {'suite': 'tests.example', 'success': True, 'tests': 1, 'skipped': 0},
                ]), \
                redirect_stdout(io.StringIO()) as output:
            status = run_tests.main([])
            summary = json.loads((Path(directory) / 'unit' / 'summary.json').read_text(encoding='utf-8'))

        self.assertEqual(status, 0)
        stub.html_report.assert_called_once()
        stub.xml_report.assert_called_once()
        self.assertIn('Scoped report code', output.getvalue())

        scope_info = summary['report_coverage']
        self.assertEqual(scope_info['registry'], 'api/reports/reports.json')
        # The excluded list is registry-derived, so it names every unregistered implementation.
        self.assertIn('allele_appearance', scope_info['excluded_implementations'])
        self.assertIn('sequence_search', scope_info['registered_reports'])

        overall, scoped = scope_info['overall'], scope_info['scoped_report_code']
        self.assertEqual(overall['num_statements'], 8)
        self.assertEqual(scoped['num_statements'], 3)
        self.assertEqual(scoped['covered_branches'], 1)


if __name__ == '__main__':
    unittest.main()
