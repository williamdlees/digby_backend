"""The behavioural baseline gate: approved floors, and what a pending gate must not do (issue #41).

[The baseline document](../../docs/python-3.9-behavioral-baseline.md) records the measured
self-contained results; this module guards the part of that evidence which has to be enforced by
machines rather than remembered.

A coverage floor is only a rule once a maintainer has approved it, so an unapproved value stays
evidence: the runner reports it as pending and changes no exit code. Once approved, the value decides
whether the self-contained run passes. The same discipline applies to floating-point tolerances,
which [the plan](../../docs/python-3.14-migration.md) allows only for explicitly identified
calculations and never as a way to make a failing comparison pass.

Two failure modes are silent without enforcement, so both are pinned here: an approved gate that is
never checked (a floor looks like protection while doing nothing), and a proposed value that starts
deciding exit codes before approval (prose quietly becoming policy).
"""

import ast
from contextlib import redirect_stdout
import io
import shutil
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import Mock, patch

from tests import run_tests


class GateSpecFixture(unittest.TestCase):
    """Write gate specs into a throwaway directory and point ``GATES_PATH`` at them."""

    def setUp(self):
        self.directory = Path(tempfile.mkdtemp(prefix='gate-spec-'))
        self.addCleanup(shutil.rmtree, str(self.directory))

    def write_spec(self, floors=None, tolerances=None):
        """Return a written gate spec with the given approved/unapproved floor entries."""

        path = self.directory / 'gates.json'
        path.write_text(json.dumps(run_tests.gate_spec(floors or {}, tolerances or [])), encoding='utf-8')
        return path

    def write_raw(self, text):
        """Return a gate spec file containing raw JSON, for shape and version failures."""

        path = self.directory / 'gates.json'
        path.write_text(text, encoding='utf-8')
        return path

    def spec_text(self, floors=None, tolerances=None):
        """Return gate-spec JSON text, bypassing ``gate_spec``'s validation of the entries it holds.

        Some tests need the loader to see a malformed file rather than a well-built one, so these go
        through ``write_raw`` instead of ``write_spec``, which cannot express invalid values.
        """

        return json.dumps({'schema_version': run_tests.GATE_SCHEMA_VERSION, 'floors': floors or {},
                           'tolerances': tolerances or []})


def floor(value=None, approved=False, approval=None):
    """Return one gate-spec entry, mirroring the shape tests/gates.json uses."""

    return {'value': value, 'approved': approved, 'approval': approval}


def tolerance(suite='tests.unit.test_qtl_results', calculations='p-values and log transforms',
              justification='see the suite docstring', approved=False, approval=None):
    """Return one gate-spec tolerance entry, mirroring the shape tests/gates.json uses."""

    return {'suite': suite, 'calculations': calculations, 'justification': justification,
            'approved': approved, 'approval': approval}


class LoaderTests(GateSpecFixture):
    """A spec is validated once at load time, so a malformed one cannot pass unnoticed."""

    def test_a_valid_spec_round_trips_through_the_loader(self):
        gates = run_tests.load_gates(self.write_spec(
            {'unit': {'line_percent': floor(60.0, approved=True, approval='issue #41')}},
            [{'suite': 'tests.unit.test_qtl_results', 'calculations': 'p-values',
              'justification': 'see the suite docstring', 'approved': False, 'approval': None}],
        ))
        self.assertEqual(gates.schema_version, run_tests.GATE_SCHEMA_VERSION)
        entry = gates.floors['unit']['line_percent']
        self.assertTrue(entry.approved)
        self.assertEqual(entry.value, 60.0)
        self.assertEqual(gates.tolerances[0].suite, 'tests.unit.test_qtl_results')

    def test_a_missing_gate_file_is_an_error_rather_than_a_silent_pass(self):
        with self.assertRaises(run_tests.GateError):
            run_tests.load_gates(self.directory / 'gates.json')

    def test_malformed_json_is_rejected(self):
        with self.assertRaises(run_tests.GateError):
            run_tests.load_gates(self.write_raw('{ not json'))

    def test_unknown_top_level_keys_are_rejected(self):
        # Adding a gate type has to be deliberate; a stray key must not read as one.
        raw = dict(run_tests.gate_spec({'unit': {'line_percent': floor(60.0)}}))
        raw['significance_gates'] = {}
        with self.assertRaisesRegex(run_tests.GateError, '(?i)unknown'):
            run_tests.load_gates(self.write_raw(json.dumps(raw)))

    def test_a_foreign_schema_version_is_rejected(self):
        # Reading another version's numbers under this rule set would enforce something else.
        spec = dict(run_tests.gate_spec({'unit': {'line_percent': floor(60.0)}}))
        spec['schema_version'] = 2
        with self.assertRaisesRegex(run_tests.GateError, '(?i)schema'):
            run_tests.load_gates(self.write_raw(json.dumps(spec)))

    def test_an_unsupported_scope_is_rejected_instead_of_never_being_enforced(self):
        # A floor named 'integration' would look enforced and never fire: no self-contained run
        # measures integration coverage, so keeping scopes to a fixed pair is the safe shape.
        with self.assertRaisesRegex(run_tests.GateError, 'scope'):
            run_tests.load_gates(self.write_spec({'integration': {'line_percent': floor(60.0)}}))

    def test_an_unknown_coverage_metric_is_rejected(self):
        with self.assertRaisesRegex(run_tests.GateError, 'metric'):
            run_tests.load_gates(self.write_spec({'unit': {'docstrings': floor(60.0)}}))

    def test_approved_gates_require_both_a_value_and_an_approval_reference(self):
        entries = [floor(None, approved=True, approval='issue #41'),
                   floor(60.0, approved=True, approval=''),
                   floor(60.0, approved=True, approval=None)]
        for entry in entries:
            with self.subTest(entry=entry):
                with self.assertRaises(run_tests.GateError):
                    run_tests.load_gates(self.write_spec({'unit': {'line_percent': entry}}))

    def test_an_approval_reference_without_approval_is_rejected(self):
        # Half-finished edits must not read as approved, nor as pending.
        with self.assertRaisesRegex(run_tests.GateError, 'approval'):
            run_tests.load_gates(self.write_spec(
                {'unit': {'line_percent': floor(60.0, approved=False, approval='issue #41')}}))

    def test_out_of_range_floor_values_are_rejected(self):
        for value in (-1.0, 0.0, 100.5, '60'):
            with self.subTest(value=value):
                with self.assertRaises(run_tests.GateError):
                    run_tests.load_gates(self.write_spec({'unit': {'line_percent': floor(value)}}))

    def test_duplicate_tolerance_entries_are_rejected(self):
        # Two entries for one suite would silently apply whichever the loader happened to keep.
        with self.assertRaisesRegex(run_tests.GateError, '(?i)duplicate'):
            run_tests.load_gates(self.write_spec({}, [tolerance(), tolerance()]))

    def test_a_tolerance_entry_without_a_justification_is_rejected(self):
        # A tolerance is a relaxation of an exact comparison, so the reason has to be recorded.
        with self.assertRaisesRegex(run_tests.GateError, 'blank'):
            run_tests.load_gates(self.write_spec({}, [tolerance(justification='')]))

    def test_a_tolerance_suite_must_name_a_unit_module_shape(self):
        # Path or bare module names would silently match nothing once enforced.
        for suite in ('tests/unit/test_qtl_results', 'test_qtl_results', 'tests.integration.test_x'):
            with self.subTest(suite=suite):
                with self.assertRaisesRegex(run_tests.GateError, 'suite'):
                    run_tests.load_gates(self.write_spec({}, [tolerance(suite=suite)]))

    def test_a_tolerance_justification_that_is_not_text_is_rejected(self):
        # ``justification`` was stripped before its type was checked, so a non-string value escaped as
        # an AttributeError from code contracted to raise GateError -- and main() catches only the
        # latter, turning a malformed spec into a traceback instead of a reported load failure.
        for justification in (123, None, [], {'why': 'x'}):
            with self.subTest(justification=justification):
                with self.assertRaises(run_tests.GateError):
                    run_tests.load_gates(self.write_raw(self.spec_text(
                        tolerances=[tolerance(justification=justification)])))

    def test_an_approved_flag_that_is_not_a_boolean_is_rejected(self):
        # ``approved`` is read by truthiness to decide whether an entry enforces or only awaits, so
        # JSON text such as "false" must not be able to turn a pending proposal into an enforced gate.
        for approved in ('true', 'false', 1, None):
            with self.subTest(approved=approved):
                specs = (self.spec_text(floors={'unit': {'line_percent': {
                    'value': 60.0, 'approved': approved, 'approval': 'issue #41'}}}),
                          self.spec_text(tolerances=[tolerance(approved=approved)]))
                for spec in specs:
                    with self.assertRaises(run_tests.GateError):
                        run_tests.load_gates(self.write_raw(spec))


class FloorEnforcementTests(GateSpecFixture):
    """Approved floors decide the exit code; pending ones only get reported."""

    # The measured self-contained baseline, as numbers a gate would compare against.
    MEASURED = {'line_percent': 51.0, 'branch_percent': 37.7}

    def gates_with(self, scope, metric, value=None, approved=False):
        entry = floor(value, approved=approved, approval='issue #41' if approved else None)
        return run_tests.load_gates(self.write_spec({scope: {metric: entry}}))

    def evaluate(self, gates):
        """Judge a spec against the measured baseline, always selecting scope ``unit``."""

        return run_tests.evaluate_coverage_floors(gates, 'unit', self.MEASURED)

    def test_a_measured_value_below_an_approved_floor_fails(self):
        failures, _ = self.evaluate(self.gates_with('unit', 'line_percent', 60.0, approved=True))
        self.assertEqual(len(failures), 1)
        # The message names the scope, metric and both numbers, so a failure says what to change.
        self.assertIn('unit line_percent', failures[0])
        self.assertIn('51.0', failures[0])
        self.assertIn('60.0', failures[0])

    def test_a_value_at_or_above_the_approved_floor_passes(self):
        # The floor equals the measured line coverage in one case and sits below it in the other;
        # only a floor above the measurement fails.
        for floor_value in (self.MEASURED['line_percent'], 20.0):
            with self.subTest(floor_value=floor_value):
                failures, _ = self.evaluate(self.gates_with('unit', 'line_percent', floor_value, approved=True))
                self.assertEqual(failures, [])

    def test_an_unapproved_value_is_pending_and_never_enforced(self):
        # This is the approval checkpoint: a proposed floor must not fail a run before a decision.
        failures, pending = self.evaluate(self.gates_with('unit', 'line_percent', 95.0))
        self.assertEqual(failures, [])
        self.assertIn('unit line_percent', '\n'.join(pending))

    def test_only_gates_for_the_selected_scope_are_evaluated(self):
        # Self-contained and combined evidence are kept distinct, so an approved 'all' floor must not
        # decide the exit code of a unit-only run.
        failures, _ = self.evaluate(self.gates_with('all', 'line_percent', 60.0, approved=True))
        self.assertEqual(failures, [])

    def test_an_unmeasured_metric_is_reported_rather_than_assumed_to_pass(self):
        # An approved floor against a metric nothing measured cannot be judged, so it is reported
        # as pending rather than counted as met.
        gates = self.gates_with('unit', 'line_percent', 60.0, approved=True)
        failures, pending = run_tests.evaluate_coverage_floors(gates, 'unit', {})
        self.assertEqual(failures, [])
        self.assertIn('line_percent', '\n'.join(pending))

    def test_a_partial_measurement_never_carries_the_unmeasured_metric_through(self):
        # Only line_percent was measured, so the branch floor must be reported as unjudgable rather
        # than silently counted as met.
        gates = run_tests.load_gates(self.write_spec({'unit': {
            'line_percent': floor(60.0, approved=True, approval='issue #41'),
            'branch_percent': floor(40.0)}}))
        failures, pending = run_tests.evaluate_coverage_floors(gates, 'unit', {'line_percent': 51.0})
        self.assertIn('unit line_percent', '\n'.join(failures))
        self.assertEqual([item.split()[1] for item in pending], ['branch_percent'])


class RunnerGateTests(unittest.TestCase):
    """The unified runner reads the spec, enforces it and records what it decided."""

    # Statement and branch counts taken from the measured self-contained baseline, because
    # generate_coverage() derives totals straight from them: a runner test that disagreed with the
    # reported figures would be testing something the real suite never does.
    COVERAGE = {'meta': {'branch_coverage': True}, 'files': {}, 'totals': {
        'covered_lines': 5034, 'num_statements': 9868,
        'covered_branches': 1572, 'num_branches': 4172}}

    def setUp(self):
        self.results = Path(tempfile.mkdtemp(prefix='gate-runner-'))
        patcher = patch.object(run_tests, 'RESULTS', self.results)
        patcher.start()
        self.addCleanup(patcher.stop)

    def write_spec(self, floors=None, tolerances=None):
        path = self.results / 'gates.json'
        path.write_text(json.dumps(run_tests.gate_spec(floors or {}, tolerances or [])), encoding='utf-8')
        return path

    def run_main(self, spec_path=None, approved=False, value=95.0):
        # An approved floor always carries its approval reference, as the loader requires.
        entry = floor(value, approved=approved, approval='issue #41' if approved else None)
        stub = Mock()
        stub.json_report.side_effect = lambda outfile: Path(outfile).write_text(
            json.dumps(self.COVERAGE), encoding='utf-8')
        output = io.StringIO()
        with patch.object(run_tests, 'GATES_PATH', spec_path or self.write_spec(
                {'unit': {'line_percent': entry}})), \
                patch.object(run_tests, 'discover_suites', return_value=[('unit', 'tests.example')]), \
                patch.object(run_tests, 'run_suites',
                             return_value=[{'suite': 'tests.example', 'success': True}]), \
                patch('coverage.Coverage', return_value=stub), redirect_stdout(output):
            status = run_tests.main([])
        summary_path = self.results / 'unit' / 'summary.json'
        return status, output.getvalue(), json.loads(summary_path.read_text(encoding='utf-8'))

    def test_a_pending_floor_does_not_change_the_exit_code(self):
        status, output, _ = self.run_main()
        self.assertEqual(status, 0)
        self.assertIn('pending approval', output)

    def test_an_approved_floor_below_the_measured_value_fails_the_run(self):
        status, output, _ = self.run_main(approved=True, value=60.0)
        self.assertEqual(status, 1)
        self.assertIn('GATE FAILED', output)

    def test_a_missing_gate_spec_fails_the_run_rather_than_crashing_it(self):
        # The documented contract is that a gate which cannot be read fails the run instead of being
        # absent from its verdict. load_gates() raises GateError for this, but main() used to reach
        # ``gates`` while it was still unbound and die with UnboundLocalError -- after coverage had
        # already been measured, so nothing recorded that a gate had never run.
        status, _, summary = self.run_main(spec_path=self.results / 'absent.json')
        gates = summary['gates']
        self.assertEqual(status, 1)
        self.assertIn('Cannot read', gates['error'])
        self.assertEqual(gates['failures'], [])
        self.assertEqual(gates['pending'], [])

    def test_a_malformed_tolerance_spec_is_reported_rather_than_raising(self):
        # main() catches GateError from load_gates(), which is what makes a bad spec a reported
        # failure rather than a traceback; this pins that the whole run survives a spec it cannot
        # read, and records why (in ``gates.error``) without claiming coverage was judged.
        path = self.results / 'gates.json'
        path.write_text(json.dumps({'schema_version': run_tests.GATE_SCHEMA_VERSION, 'floors': {},
                                    'tolerances': [{
                                        'suite': 'tests.unit.test_qtl_results',
                                        'calculations': 'p-values and log transforms',
                                        'justification': 123, 'approved': False, 'approval': None}]}),
                        encoding='utf-8')
        status, _, summary = self.run_main(spec_path=path)
        gates = summary['gates']
        self.assertEqual(status, 1)
        self.assertEqual(gates['failures'], [])
        self.assertEqual(gates['pending'], [])
        self.assertTrue(gates['error'])

    def test_summary_records_enforced_and_pending_gates_separately(self):
        # The proposed floor is above the measured value, so it would fail if enforced; pending and
        # failed have to stay separable rather than merged into one 'did not meet' list.
        _, _, summary = self.run_main()
        gates = summary['gates']
        self.assertEqual(gates['scope'], 'unit')
        self.assertEqual(gates['failures'], [])
        self.assertIn('line_percent', [item.split()[1] for item in gates['pending']])


class RepositoryGateConsistencyTests(unittest.TestCase):
    """The committed spec is checked against the repository it describes."""

    @property
    def gates(self):
        return run_tests.load_gates()

    def test_the_committed_spec_loads_under_the_current_rules(self):
        # load_gates() validates shape and approval discipline; asserting the real file passes says
        # what a corrupt or missing gate spec would otherwise hide.
        self.assertTrue(self.gates.floors)
        self.assertTrue(self.gates.tolerances)

    def test_every_declared_tolerance_names_a_unit_suite_that_exists(self):
        stems = {path.stem for path in (run_tests.ROOT / 'tests' / 'unit').glob('test_*.py')}
        for entry in self.gates.tolerances:
            self.assertIn(entry.suite.split('.')[-1], stems, msg=f'unknown suite {entry.suite!r}')

    def test_every_unit_suite_using_approximate_comparisons_is_declared(self):
        # A new tolerance is a scientific decision rather than a style choice. Undeclared ones fail
        # here instead of widening an existing approval silently. The loader already rejects a blank
        # justification, so the repository-level guards only check what load_gates() cannot see:
        # which suites exist and which ones actually relax comparisons.
        declared = {entry.suite.split('.')[-1] for entry in self.gates.tolerances}
        measured = set()
        for path in sorted((run_tests.ROOT / 'tests' / 'unit').glob('test_*.py')):
            if approximate_comparisons(path):
                measured.add(path.stem)
        self.assertEqual(measured, declared, msg='tolerance inventory does not match tests/unit')


def approximate_comparisons(path):
    """Return the line numbers of calls that accept an approximate-comparison argument.

    Matching on keyword names rather than substrings matters here: ``expires_delta=`` is a token
    lifetime, not a tolerance. Only ``assertAlmostEqual``/``isclose`` calls and any call carrying
    ``places``, ``delta``, ``rel`` or ``abs`` counts.
    """

    tree = ast.parse(path.read_text(encoding='utf-8'), filename=str(path))
    approximate_keywords = frozenset(('places', 'delta', 'rel', 'abs'))
    lines = set()
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call) or not node.args:
            continue
        name = node.func.id if isinstance(node.func, ast.Name) else node.func.attr.split('.')[-1]
        if name == 'assertAlmostEqual' or name == 'isclose':
            lines.add(node.lineno)
        elif {keyword.arg for keyword in node.keywords} & approximate_keywords:
            lines.add(node.lineno)
    return sorted(lines)


if __name__ == '__main__':
    unittest.main()
