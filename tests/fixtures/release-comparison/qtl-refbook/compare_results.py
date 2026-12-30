#!/usr/bin/env python3
"""Exact-first comparison of two probe_qtl_refbook.py evidence bundles.

    python -I compare_results.py --ref <evidence/ref> --cand <evidence/cand> \
        --out comparison.json [--markdown comparison.md]

Reads probe.json from each side's evidence directory and classifies every
scenario:

  PASS       - same HTTP status on both sides, matching the approved expectation,
               all approved facts held on both sides, and identical canonicalized
               payload digests.
  FAIL       - any of those broke; differences are recorded verbatim, with no
               tolerance applied (issue #112: a new tolerance needs prior
               maintainer approval).
  UNVERIFIED - one side failed to start or the request errored, so the case was
               never established rather than passed.

Also compares side-level provenance: database digests before and after startup,
the startup schema top-up column, and the MADC index shape summary. Payload files
stay in their evidence directories for inspection; only hashes and recorded
facts cross into this report, which keeps request/response payloads out of the
repository while still letting any difference be chased down on disk.
"""

import argparse
import json
import sys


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


def provenance_comparison(ref, cand):
    """Side-level facts that must hold for the comparison to mean anything."""
    out = {}
    ref_pre = ref.get('db_digests_pre_startup', {})
    cand_pre = cand.get('db_digests_pre_startup', {})
    out['pre_startup_digests_match'] = ref_pre == cand_pre and bool(ref_pre)

    ref_post = ref.get('db_digests_post_startup', {})
    cand_post = cand.get('db_digests_post_startup', {})
    out['post_startup_digests_match_across_sides'] = ref_post == cand_post and bool(ref_post)
    changed = sorted({rel for rel, digest in ref_post.items()
                      if ref_pre.get(rel) != digest})
    out['databases_topped_up_at_startup'] = changed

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

    ids = sorted(set(ref.get('scenarios', {})) | set(cand.get('scenarios', {})))
    results = {}
    counts = {'PASS': 0, 'FAIL': 0, 'UNVERIFIED': 0}
    for sid in ids:
        verdict, reasons = classify(ref.get('scenarios', {}).get(sid),
                                    cand.get('scenarios', {}).get(sid))
        if side_error:
            verdict, reasons = 'UNVERIFIED', list(reasons) + ['side startup failed: ' + json.dumps(side_error)]
        results[sid] = {'verdict': verdict, 'reasons': reasons}
        counts[verdict] += 1

    report = {
        'ref_revision': ref.get('revision'),
        'cand_revision': cand.get('revision'),
        'ref_python': ref.get('python'),
        'cand_python': cand.get('python'),
        'side_error': side_error,
        'provenance': provenance_comparison(ref, cand),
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
