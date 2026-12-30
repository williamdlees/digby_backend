"""Regression tests for the issue #112 QTL/refbook comparison tooling.

These lock in three review findings against ``tests/fixtures/release-comparison/qtl-refbook``:

* ``compare_results.py`` must not let mismatched (or missing) pre-startup input
  digests produce PASS verdicts - comparing two different inputs proves nothing,
  so every scenario has to come back UNVERIFIED when input identity is not established.
* ``compare_results.py`` must derive its case list from the approved scenario table,
  not from whatever the two sides happened to record: if both startups fail, the
  report still has to show all 22 approved scenarios as UNVERIFIED, never zero cases.
* ``probe_qtl_refbook.py`` must record post-startup database digests even when
  application startup fails, because a crashing startup can still have written to
  the databases; without that record the comparison cannot say what each side changed.

Every test runs the real scripts as subprocesses (the documented ``python -I``
invocation) against synthetic evidence bundles or a synthetic broken tree, so no
test touches the network, the MADC service or application code. The approved
scenario table is imported from ``probe_qtl_refbook.py`` itself, keeping the
expected case list single-sourced.
"""

import importlib.util
import json
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FIXTURE_DIR = ROOT / 'tests' / 'fixtures' / 'release-comparison' / 'qtl-refbook'
COMPARE_SCRIPT = FIXTURE_DIR / 'compare_results.py'
PROBE_SCRIPT = FIXTURE_DIR / 'probe_qtl_refbook.py'


def _load_approved_ids():
    """The approved scenario ids, read from the probe script's own table."""
    spec = importlib.util.spec_from_file_location('probe_qtl_refbook', PROBE_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return sorted(module.APPROVED)


APPROVED_IDS = _load_approved_ids()


def write_side(root, name, record):
    """Create <root>/<name>/probe.json and return its directory."""
    side_dir = root / name
    side_dir.mkdir(parents=True, exist_ok=True)
    with open(side_dir / 'probe.json', 'w') as handle:
        json.dump(record, handle, indent=2, sort_keys=True)
    return side_dir


def recorded_scenario(status=200, expected_status=None, payload_sha='1' * 64):
    """One successfully recorded scenario entry, as probe_qtl_refbook writes it."""
    return {
        'path': '/api/x',
        'params': {},
        'status': status,
        'expected_status': status if expected_status is None else expected_status,
        'payload_sha256': payload_sha,
        'facts_ok': True,
        'failed_facts': [],
        'notes': {},
    }


def scenarios_for(ids):
    return {sid: recorded_scenario() for sid in ids}


def run_compare(ref_dir, cand_dir, out_path):
    """Run compare_results.py the documented way; return (process, comparison)."""
    process = subprocess.run(
        [sys.executable, '-I', str(COMPARE_SCRIPT),
         '--ref', str(ref_dir), '--cand', str(cand_dir), '--out', str(out_path)],
        capture_output=True, text=True)
    comparison = None
    if out_path.exists():
        with open(out_path) as handle:
            comparison = json.load(handle)
    return process, comparison


class CompareResultsVerdictTests(unittest.TestCase):
    """compare_results.py verdict logic against synthetic evidence bundles."""

    def test_matching_inputs_and_payloads_pass_every_approved_scenario(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            digests = {'study_data/VDJbase/db/Human/IGH/db.sqlite3': 'a' * 64,
                       'study_data/Genomic/db/Human/IGH/db.sqlite3': 'b' * 64}
            ref = write_side(root, 'ref', {
                'revision': 'refrev', 'python': 'py', 'error': None,
                'db_digests_pre_startup': digests,
                'db_digests_post_startup': digests,
                'scenarios': scenarios_for(APPROVED_IDS),
            })
            cand = write_side(root, 'cand', {
                'revision': 'candrev', 'python': 'py', 'error': None,
                'db_digests_pre_startup': dict(digests),
                'db_digests_post_startup': dict(digests),
                'scenarios': scenarios_for(APPROVED_IDS),
            })
            process, comparison = run_compare(ref, cand, root / 'comparison.json')
            self.assertEqual(process.returncode, 0, process.stderr)
            self.assertEqual(comparison['counts'],
                             {'FAIL': 0, 'PASS': len(APPROVED_IDS), 'UNVERIFIED': 0})
            self.assertEqual(sorted(comparison['scenarios']), APPROVED_IDS)
            for entry in comparison['scenarios'].values():
                self.assertEqual(entry['verdict'], 'PASS')

    def test_payload_mismatch_fails_when_inputs_are_established(self):
        # The startup/input blockers must not swallow a genuine failure: inputs
        # match and neither side errored, so differing payload digests stay FAIL
        # instead of being downgraded to UNVERIFIED.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            digests = {'study_data/VDJbase/db/Human/IGH/db.sqlite3': 'a' * 64}
            ref = write_side(root, 'ref', {
                'revision': 'refrev', 'python': 'py', 'error': None,
                'db_digests_pre_startup': digests,
                'db_digests_post_startup': dict(digests),
                'scenarios': scenarios_for(APPROVED_IDS),
            })
            cand = write_side(root, 'cand', {
                'revision': 'candrev', 'python': 'py', 'error': None,
                'db_digests_pre_startup': dict(digests),
                'db_digests_post_startup': dict(digests),
                'scenarios': {sid: {**recorded_scenario(), 'payload_sha256': '2' * 64}
                              for sid in APPROVED_IDS},
            })
            process, comparison = run_compare(ref, cand, root / 'comparison.json')
            self.assertEqual(process.returncode, 0, process.stderr)
            self.assertTrue(comparison['provenance']['pre_startup_digests_match'])
            self.assertEqual(comparison['counts'],
                             {'PASS': 0, 'FAIL': len(APPROVED_IDS), 'UNVERIFIED': 0})
            for sid, entry in comparison['scenarios'].items():
                self.assertEqual(entry['verdict'], 'FAIL', 'sid %s' % sid)
                self.assertTrue(any('payload digests differ' in reason
                                    for reason in entry['reasons']), 'sid %s' % sid)

    def test_mismatched_input_digests_cannot_produce_pass(self):
        # Review finding 1: identical scenario records on both sides, but the two
        # sides ran on different inputs. Every verdict must be UNVERIFIED.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ref_pre = {'study_data/VDJbase/db/Human/IGH/db.sqlite3': 'a' * 64}
            cand_pre = {'study_data/VDJbase/db/Human/IGH/db.sqlite3': 'c' * 64}
            ref = write_side(root, 'ref', {
                'revision': 'refrev', 'python': 'py', 'error': None,
                'db_digests_pre_startup': ref_pre,
                'db_digests_post_startup': dict(ref_pre),
                'scenarios': scenarios_for(APPROVED_IDS),
            })
            cand = write_side(root, 'cand', {
                'revision': 'candrev', 'python': 'py', 'error': None,
                'db_digests_pre_startup': cand_pre,
                'db_digests_post_startup': dict(cand_pre),
                'scenarios': scenarios_for(APPROVED_IDS),
            })
            process, comparison = run_compare(ref, cand, root / 'comparison.json')
            self.assertEqual(process.returncode, 0, process.stderr)
            self.assertFalse(comparison['provenance']['pre_startup_digests_match'])
            self.assertEqual(comparison['counts'],
                             {'FAIL': 0, 'PASS': 0, 'UNVERIFIED': len(APPROVED_IDS)})
            for sid, entry in comparison['scenarios'].items():
                self.assertNotEqual(entry['verdict'], 'PASS', 'sid %s' % sid)
                self.assertEqual(entry['verdict'], 'UNVERIFIED')

    def test_missing_input_digests_cannot_produce_pass(self):
        # Review finding 1, second face: a side with no recorded input digests at
        # all has unestablished input identity - nothing may pass on it.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ref_pre = {'study_data/VDJbase/db/Human/IGH/db.sqlite3': 'a' * 64}
            ref = write_side(root, 'ref', {
                'revision': 'refrev', 'python': 'py', 'error': None,
                'db_digests_pre_startup': ref_pre,
                'db_digests_post_startup': dict(ref_pre),
                'scenarios': scenarios_for(APPROVED_IDS),
            })
            cand = write_side(root, 'cand', {
                'revision': 'candrev', 'python': 'py', 'error': None,
                'db_digests_pre_startup': {},
                'db_digests_post_startup': {},
                'scenarios': scenarios_for(APPROVED_IDS),
            })
            process, comparison = run_compare(ref, cand, root / 'comparison.json')
            self.assertEqual(process.returncode, 0, process.stderr)
            self.assertFalse(comparison['provenance']['pre_startup_digests_match'])
            self.assertEqual(comparison['counts'],
                             {'FAIL': 0, 'PASS': 0, 'UNVERIFIED': len(APPROVED_IDS)})

    def test_both_startup_failures_still_report_every_approved_scenario(self):
        # Review finding 2: neither side recorded scenarios; the report must still
        # list all approved cases as UNVERIFIED rather than reporting zero cases.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            digests = {'study_data/VDJbase/db/Human/IGH/db.sqlite3': 'a' * 64}
            ref = write_side(root, 'ref', {
                'revision': 'refrev', 'python': 'py',
                'error': 'NoSuchTableError: Allele',
                'db_digests_pre_startup': digests,
                'db_digests_post_startup': dict(digests),
            })
            cand = write_side(root, 'cand', {
                'revision': 'candrev', 'python': 'py',
                'error': 'NoSuchTableError: Allele',
                'db_digests_pre_startup': dict(digests),
                'db_digests_post_startup': dict(digests),
            })
            process, comparison = run_compare(ref, cand, root / 'comparison.json')
            self.assertEqual(process.returncode, 0, process.stderr)
            self.assertEqual(sorted(comparison['scenarios']), APPROVED_IDS)
            self.assertEqual(len(comparison['scenarios']), len(APPROVED_IDS))
            self.assertEqual(comparison['counts'],
                             {'FAIL': 0, 'PASS': 0, 'UNVERIFIED': len(APPROVED_IDS)})
            for entry in comparison['scenarios'].values():
                self.assertEqual(entry['verdict'], 'UNVERIFIED')

    def test_startup_failure_gives_every_scenario_a_reason(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            digests = {'study_data/VDJbase/db/Human/IGH/db.sqlite3': 'a' * 64}
            ref = write_side(root, 'ref', {
                'revision': 'refrev', 'python': 'py',
                'error': 'boom', 'db_digests_pre_startup': digests,
                'db_digests_post_startup': dict(digests),
            })
            cand = write_side(root, 'cand', {
                'revision': 'candrev', 'python': 'py',
                'error': 'boom', 'db_digests_pre_startup': dict(digests),
                'db_digests_post_startup': dict(digests),
            })
            process, comparison = run_compare(ref, cand, root / 'comparison.json')
            self.assertEqual(process.returncode, 0, process.stderr)
            for entry in comparison['scenarios'].values():
                self.assertTrue(entry['reasons'], 'verdict %s has no reasons' % entry['verdict'])


class CompareResultsProvenanceTests(unittest.TestCase):
    """Side-level provenance recording in compare_results.py."""

    def test_topups_are_recorded_per_side(self):
        # Review finding 3 support: the report must be able to say what EACH side
        # changed at startup, not just the reference side.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            vdb = 'study_data/VDJbase/db/Human/IGH/db.sqlite3'
            gdb = 'study_data/Genomic/db/Human/IGH/db.sqlite3'
            ref_pre = {vdb: 'a' * 64, gdb: 'b' * 64}
            ref_post = {vdb: 'c' * 64, gdb: 'b' * 64}
            cand_post = {vdb: 'a' * 64, gdb: 'b' * 64}
            ref = write_side(root, 'ref', {
                'revision': 'refrev', 'python': 'py', 'error': None,
                'db_digests_pre_startup': ref_pre,
                'db_digests_post_startup': ref_post,
                'scenarios': scenarios_for(APPROVED_IDS),
            })
            cand = write_side(root, 'cand', {
                'revision': 'candrev', 'python': 'py', 'error': None,
                'db_digests_pre_startup': dict(ref_pre),
                'db_digests_post_startup': cand_post,
                'scenarios': scenarios_for(APPROVED_IDS),
            })
            process, comparison = run_compare(ref, cand, root / 'comparison.json')
            self.assertEqual(process.returncode, 0, process.stderr)
            provenance = comparison['provenance']
            self.assertTrue(provenance['pre_startup_digests_match'])
            self.assertFalse(provenance['post_startup_digests_match_across_sides'])
            self.assertEqual(provenance['ref_databases_changed_at_startup'], [vdb])
            self.assertEqual(provenance['cand_databases_changed_at_startup'], [])


class ProbeStartupFailureTests(unittest.TestCase):
    """probe_qtl_refbook.py must record post-startup state even when startup fails."""

    @staticmethod
    def _build_world(root):
        """Synthetic tree whose load_app mutates a database before failing."""
        tree = root / 'tree'
        (tree / 'tests').mkdir(parents=True)
        (tree / 'tests' / '__init__.py').write_text('')
        (tree / 'tests' / 'support.py').write_text(
            'import os\n'
            '\n'
            'def load_app(integration=False):\n'
            '    path = os.path.join(os.environ["DIGBY_TEST_STATIC_PATH"],\n'
            '                        "study_data/VDJbase/db/Human/IGH/db.sqlite3")\n'
            '    with open(path, "ab") as handle:\n'
            '        handle.write(b"mutation-during-startup\\n")\n'
            '    raise RuntimeError("simulated startup failure")\n')

        static = root / 'static'
        for rel in ('study_data/VDJbase/db/Human/IGH', 'study_data/Genomic/db/Human/IGH'):
            (static / rel).mkdir(parents=True)
            conn = sqlite3.connect(str(static / rel / 'db.sqlite3'))
            conn.execute('CREATE TABLE sample (id INTEGER PRIMARY KEY)')
            conn.commit()
            conn.close()
        return tree, static

    def test_startup_failure_records_post_startup_digests(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree, static = self._build_world(root)
            out = root / 'evidence'
            process = subprocess.run(
                [sys.executable, '-I', str(PROBE_SCRIPT),
                 '--tree', str(tree), '--static', str(static),
                 '--side', 'cand', '--revision', 'testrev', '--out', str(out)],
                capture_output=True, text=True)
            self.assertNotEqual(process.returncode, 0, 'a failed startup must signal failure')

            probe_path = out / 'probe.json'
            self.assertTrue(probe_path.exists(), process.stderr)
            with open(probe_path) as handle:
                record = json.load(handle)

            self.assertIn('simulated startup failure', record.get('error', ''))
            self.assertEqual(record['status'], 'UNVERIFIED')
            pre = record.get('db_digests_pre_startup')
            post = record.get('db_digests_post_startup')
            self.assertIsNotNone(pre, 'pre-startup digests must be recorded')
            self.assertIsNotNone(post, 'post-startup digests must be recorded even on startup failure')
            mutated = 'study_data/VDJbase/db/Human/IGH/db.sqlite3'
            self.assertNotEqual(post[mutated], pre[mutated],
                                'the mutation made during failed startup must show up')

    def test_startup_failure_still_writes_startup_log(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tree, static = self._build_world(root)
            out = root / 'evidence'
            subprocess.run(
                [sys.executable, '-I', str(PROBE_SCRIPT),
                 '--tree', str(tree), '--static', str(static),
                 '--side', 'cand', '--revision', 'testrev', '--out', str(out)],
                capture_output=True, text=True)
            self.assertTrue((out / 'startup-cand.log').exists())


if __name__ == '__main__':
    unittest.main()
