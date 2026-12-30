#!/usr/bin/env python3
"""Exact-first comparison of two probe_qtl_refbook.py evidence bundles.

    python -I compare_results.py --ref <evidence/ref> --cand <evidence/cand> \
        --out comparison.json [--markdown comparison.md]

Reads probe.json from each side's evidence directory and classifies every
approved scenario (the case list comes from probe_qtl_refbook.APPROVED plus any
extra ids recorded on either side, so a side that recorded nothing - both
startups failed, say - still reports all 22 approved cases as UNVERIFIED rather
than zero cases):

  PASS       - same HTTP status on both sides, matching the approved expectation,
               all approved facts held on both sides, identical canonicalized
               payload digests, AND established input identity: the pre-startup
               database digests recorded by both sides must be present and equal.
  FAIL       - any of those broke; differences are recorded verbatim, with no
               tolerance applied (issue #112: a new tolerance needs prior
               maintainer approval).
  UNVERIFIED - one side failed to start, the request errored, or input identity
               is not established (missing or differing pre-startup digests), so
               the case was never established rather than passed. Comparing two
               different inputs proves nothing, so mismatched inputs downgrade
               every verdict to UNVERIFIED instead of PASS.

Also compares side-level provenance: database digests before and after startup
(including which databases each side changed at startup), the startup schema
top-up column, and the MADC index shape summary. Payload files stay in their
evidence directories for inspection; only hashes and recorded facts cross into
this report, which keeps request/response payloads out of the repository while
still letting any difference be chased down on disk.
"""

import argparse
import json
import os
import sys

# The approved scenario table is single-sourced from the probe script next to
# this one; -I invocations keep this directory off sys.path, so add it back.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from probe_qtl_refbook import APPROVED  # noqa: E402

APPROVED_IDS = tuple(sorted(APPROVED))


def load_side(path):
    with open(path) as handle:
        return json.load(handle)


def classify(ref_scenario, cand_scenario):
    """(verdict, reasons) for one scenario id."""
    reasons = []
    if ref_scenario is None or cand_scenario is None:
        return 'UNVERIFIED', ['scenario missing from one side']

    ref_error = ref_scenario.get('error')
    cand_error = cand_scenario.get('error')
    if ref_error or cand_error or ref_scenario.get('status') is None or cand_scenario.get('status') is None:
        return 'UNVERIFIED', [
            'ref error: %s' % ref_error,
            'cand error: %s' % cand_error,
        ]

    status_mismatch = ref_scenario['status'] != cand_scenario['status']
    expected_mismatch = any(
        s.get('status') != s.get('expected_status') for s in (ref_scenario, cand_scenario))
    facts_mismatch = any(not s.get('facts_ok', True) for s in (ref_scenario, cand_scenario))
    sha_mismatch = ref_scenario.get('payload_sha256') != cand_scenario.get('payload_sha256')

    if status_mismatch:
        reasons.append('status differs across revisions: %s vs %s'
                       % (ref_scenario['status'], cand_scenario['status']))
    if expected_mismatch:
        reasons.append('status does not match approved expectation on at least one side')
    if facts_mismatch:
        for side, s in (('ref', ref_scenario), ('cand', cand_scenario)):
            if not s.get('facts_ok', True):
                reasons.append('%s failed approved facts: %s' % (side, json.dumps(s['failed_facts'])))
    if sha_mismatch:
        reasons.append('payload digests differ: ref %s / cand %s'
                       % (ref_scenario.get('payload_sha256'), cand_scenario.get('payload_sha256')))

    if reasons:
        return 'FAIL', reasons
    return 'PASS', []


def _changed_at_startup(pre, post):
    """Databases whose digest changed between the pre- and post-startup records."""
    return sorted(rel for rel, digest in post.items() if pre.get(rel) != digest)


def provenance_comparison(ref, cand):
    """Side-level facts that must hold for the comparison to mean anything."""
    out = {}
    ref_pre = ref.get('db_digests_pre_startup', {})
    cand_pre = cand.get('db_digests_pre_startup', {})
    out['pre_startup_digests_match'] = ref_pre == cand_pre and bool(ref_pre)

    ref_post = ref.get('db_digests_post_startup', {})
    cand_post = cand.get('db_digests_post_startup', {})
    out['post_startup_digests_match_across_sides'] = ref_post == cand_post and bool(ref_post)
    # Each side's startup mutations are recorded separately: a report that only
    # lists the reference side's changes cannot say what the candidate did (and
    # probe_qtl_refbook.py records post-startup digests even when startup fails,
    # because a crashing startup can still have written to the databases).
    out['ref_databases_changed_at_startup'] = _changed_at_startup(ref_pre, ref_post)
    out['cand_databases_changed_at_startup'] = _changed_at_startup(cand_pre, cand_post)

    out['schema_topup_agreement'] = (ref.get('sample_asc_genotype_column')
                                     == cand.get('sample_asc_genotype_column'))
    out['madc_index_summary_match'] = (ref.get('madc_index_summary')
                                       == cand.get('madc_index_summary'))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ref', required=True)
    parser.add_argument('--cand', required=True)
    parser.add_argument('--out', required=True, help='comparison.json to write')
    parser.add_argument('--markdown', help='optional markdown table of the verdicts')
    args = parser.parse_args()

    ref = load_side(args.ref + '/probe.json')
    cand = load_side(args.cand + '/probe.json')

    side_error = None
    if ref.get('error'):
        side_error = {'ref': ref['error']}
    if cand.get('error'):
        side_error = dict(side_error or {}, cand=cand['error'])

    provenance = provenance_comparison(ref, cand)
    # Issue #112 review findings: a side startup failure and mismatched (or
    # missing) pre-startup input digests each downgrade EVERY scenario to
    # UNVERIFIED regardless of its own verdict - two different inputs cannot
    # establish equivalence, so no PASS may survive. Built once before the
    # loop: these reasons never vary per scenario id.
    blockers = []
    if side_error:
        blockers.append('side startup failed: ' + json.dumps(side_error))
    if not provenance['pre_startup_digests_match']:
        blockers.append('pre-startup input digests differ across sides or are '
                        'missing; see provenance.pre_startup_digests_match')

    ids = sorted(set(APPROVED_IDS)
                 | set(ref.get('scenarios', {})) | set(cand.get('scenarios', {})))
    results = {}
    counts = {'PASS': 0, 'FAIL': 0, 'UNVERIFIED': 0}
    for sid in ids:
        verdict, reasons = classify(ref.get('scenarios', {}).get(sid),
                                    cand.get('scenarios', {}).get(sid))
        if blockers:
            verdict, reasons = 'UNVERIFIED', reasons + blockers
        results[sid] = {'verdict': verdict, 'reasons': reasons}
        counts[verdict] += 1

    report = {
        'ref_revision': ref.get('revision'),
        'cand_revision': cand.get('revision'),
        'ref_python': ref.get('python'),
        'cand_python': cand.get('python'),
        'side_error': side_error,
        'provenance': provenance,
        'scenarios': results,
        'counts': counts,
    }

    with open(args.out, 'w') as handle:
        json.dump(report, handle, indent=2, sort_keys=True)
        handle.write('\n')

    if args.markdown:
        lines = ['| Scenario | Verdict | Detail |', '| --- | --- | --- |']
        for sid in ids:
            entry = results[sid]
            detail = '; '.join(entry['reasons']) or 'statuses match approved expectation, payloads byte-identical'
            lines.append('| %s | %s | %s |' % (sid, entry['verdict'], detail))
        with open(args.markdown, 'w') as handle:
            handle.write('\n'.join(lines) + '\n')

    print(json.dumps(counts))
    for sid in ids:
        entry = results[sid]
        if entry['verdict'] != 'PASS':
            print('%s %s: %s' % (sid, entry['verdict'], json.dumps(entry['reasons'])))
    return 0


if __name__ == '__main__':
    sys.exit(main())
