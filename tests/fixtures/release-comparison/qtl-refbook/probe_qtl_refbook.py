#!/usr/bin/env python3
"""Issue each approved QTL/refbook scenario once against a single revision tree.

One side of the comparison: this script loads the application from ``--tree`` with
its own ``tests.support.load_app(integration=True)`` against the static data tree
``--static``, issues every approved GET request exactly once, and writes the
evidence bundle to ``--out`` (probe.json plus one payload file per scenario).
Nothing here compares two revisions - run it twice, once per side, then run
compare_results.py over both output directories.

Run under the interpreter of the environment built for that revision's pins:

    python -I probe_qtl_refbook.py \
        --tree /path/to/worktree --static /path/to/static-root \
        --side ref --revision <sha> --out /path/to/evidence/ref

``-I`` keeps the interpreter from adding this script's directory to ``sys.path``;
the tree is inserted explicitly instead, so the target revision's own code and
``tests/support.py`` are what runs. All requests are unauthenticated GETs against
the committed public test configuration (JWT_USER/JWT_PASSWORD empty), against
public repositories and the public MADC service - no credentials appear in any
output, and only public data leaves this process.

Provenance: database digests are recorded before application startup (the
approved-input copies) and again after startup (repository code tops up schema at
load). Any drift is reported, not hidden. Post-startup state is recorded even
when startup fails: a crashing startup can still have written to the databases,
and without that record the comparison report cannot say what each side changed
(issue #112 review finding).
"""

import argparse
import contextlib
import glob
import hashlib
import importlib.metadata
import io
import json
import os
import sqlite3
import sys
import warnings
from urllib.parse import urlencode


APPROVED = {
    # issue #112 approval table: expected HTTP status and the facts each response
    # must carry. `facts` entries are (description, dotted-key-path, expected).
    'E1':  ('/api/qtl/species_and_loci', {}, 200, []),
    'E2':  ('/api/qtl/ascs/Human/IGH', {}, 200, []),
    'E3':  ('/api/qtl/manhattan/Human/IGH', {}, 200, [('pos sorted ascending', 'order.ascending', True)]),
    'E4':  ('/api/qtl/usage_summary/Human', {}, 200, []),
    'E5':  ('/api/qtl/variant/Human/IGH/igh_61383', {}, 200, []),
    'E6':  ('/api/qtl/region/Human/IGH/igh_61383', {}, 200, [('default window size', 'window.size', 20000)]),
    'E7':  ('/api/qtl/gene_summary/Human/IGH', {}, 200, []),
    'E8a': ('/api/qtl/pairing_variants/Human/IGH', {}, 400, []),  # wording checked in evaluate()
    'E8b': ('/api/qtl/pairing_variants/Human/IGH', {'conditional': 'P(J|D)'}, 200, []),
    'E9':  ('/api/qtl/search/Human', {}, 200, [('variants empty', 'variants', []), ('genes empty', 'genes', [])]),
    'E10a': ('/api/qtl/variant_lookup/Human/igh_61383', {}, 200, [
        ('locus', 'locus', 'IGH'),
        ('top-level key set', '#keys', ['associations', 'dbsnp', 'genotype_counts', 'has_genotypes',
                                        'locus', 'min_genotype_group', 'n_significant', 'n_tested',
                                        'thresholds', 'variant']),
    ]),
    'E10b': ('/api/qtl/variant_lookup/Human/igh_999999', {}, 404, [('error message present', 'message_present', True)]),
    'F1':  ('/api/refbook/species_and_loci', {}, 200, []),
    'F2':  ('/api/refbook/projects/Human/IGH', {}, 200, [('project count', '#count', 19)]),
    'F3':  ('/api/refbook/samples/Human/IGH', {}, 200, [('sample count', '#count', 1361)]),
    'F4':  ('/api/refbook/summary', {}, 200, [
        ('samples', 'samples', 1361), ('projects', 'projects', 19),
        ('datasets', 'datasets', 1), ('species', 'species', 1),
    ]),
    'F5':  ('/api/refbook/ascs_in_locus/Human/IGH', {}, 200, [
        ('asc count', '#count', 97), ('ascs sorted', 'order.sorted', True),
        ('no orphons', 'order.no_orphon', True),
    ]),
    'F6':  ('/api/refbook/ascs_overview/Human/IGH/IGHD1-1', {}, 200, [
        ('total alleles', 'total', 3), ('novel alleles', 'novel', 1), ('baseline alleles', 'baseline', 2),
    ]),
    'F7':  ('/api/refbook/sunburst/Human/IGH', {}, 200, [('levels', 'levels', ['chain', 'gene_type', 'subgroup', 'asc', 'allele'])]),
    'T1':  ('/api/refbook/asc_tree/Human/IGH/IGHV1-69', {}, 200, [
        ('labels count', 'labels.count', 81), ('merge count', 'merges.count', 80),
        ('order length', 'order.length', 81), ('columns', 'columns', 320),
        ('metric', 'metric', 'hamming_gapped'), ('gapped', 'gapped', True),
    ]),
    'T2':  ('/api/refbook/asc_tree/Human/IGH/IGHJ2', {}, 200, [
        ('labels count', 'labels.count', 1), ('merge count', 'merges.count', 0),
        ('order length', 'order.length', 1), ('columns', 'columns', 53),
        ('metric', 'metric', 'edit'), ('gapped', 'gapped', False),
    ]),
    'T3':  ('/api/refbook/asc_tree/Human/IGH/FAKENOTREAL', {}, 404, [('error message present', 'message_present', True)]),
}

# E8a's approved fact is the documented error wording; checked in evaluate().
E8A_MESSAGE = 'conditional must be one of'


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def canonical_sha(payload):
    """sha256 of the payload serialized canonically (sorted keys, compact)."""
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode('utf-8')).hexdigest()


def dig(obj, path):
    """Follow a dotted key path into a dict/list; '#count'/'#keys' are sentinels."""
    if path == 'message_present':
        return bool(obj.get('message')) if isinstance(obj, dict) else False
    if path == '#count':
        if isinstance(obj, dict) and 'projects' in obj:
            return len(obj['projects'])
        if isinstance(obj, dict) and 'samples' in obj:
            return len(obj['samples'])
        if isinstance(obj, dict) and 'ascs' in obj:
            return len(obj['ascs'])
        if path == '#count':
            raise KeyError('no countable list at top level')
    if path == '#keys':
        return sorted(obj.keys())
    value = obj
    for part in path.split('.'):
        if part.isdigit():
            value = value[int(part)]
        elif part == 'count':
            value = len(value)
        elif part == 'length':
            value = len(value)
        else:
            value = value[part]
    return value


def evaluate(sid, payload):
    """(facts_ok, failed_facts, recorded_notes). Facts are approved #112 expectations."""
    path, _params, expected_status, facts = APPROVED[sid]
    failed = []
    notes = {}

    if sid == 'E1':
        # approved: the catalogue includes Human IGH project P28
        try:
            human_projects = payload.get('projects', {}).get('Human') or []
            human_loci = payload.get('loci', {}).get('Human') or []
            notes['human_projects'] = sorted(human_projects)
            notes['human_loci'] = sorted(human_loci)
            ok_p28 = 'P28' in human_projects
            ok_igh = 'IGH' in human_loci
        except AttributeError:
            ok_p28 = ok_igh = False
        if not ok_p28:
            failed.append({'fact': 'project P28 listed for Human', 'key': 'projects.Human', 'expected': ['P28']})
        if not ok_igh:
            failed.append({'fact': 'locus IGH listed for Human', 'key': 'loci.Human', 'expected': ['IGH']})

    elif sid == 'E3':
        points = dig(payload, 'points')
        pos = [p['pos'] for p in points]
        notes['n_points'] = len(points)
        notes['order_ascending'] = all(a <= b for a, b in zip(pos, pos[1:]))
        for name, key, expected in facts:
            if key == 'order.ascending':
                ok = notes['order_ascending']
            else:
                ok = dig(payload, key) == expected
            if not ok:
                failed.append({'fact': name, 'key': key, 'expected': expected})

    elif sid == 'F5':
        ascs = dig(payload, 'ascs')
        notes['n_ascs'] = len(ascs)
        notes['sorted'] = ascs == sorted(ascs)
        notes['no_orphon'] = not any('/OR' in a for a in ascs)
        for name, key, expected in facts:
            if key == 'order.sorted':
                ok = notes['sorted']
            elif key == 'order.no_orphon':
                ok = notes['no_orphon']
            elif key == '#count':
                ok = len(ascs) == expected
            else:
                ok = dig(payload, key) == expected
            if not ok:
                failed.append({'fact': name, 'key': key, 'expected': expected})

    elif sid in ('T1', 'T2'):
        for name, key, expected in facts:
            try:
                ok = dig(payload, key) == expected
            except (KeyError, IndexError, TypeError):
                ok = False
            if not ok:
                failed.append({'fact': name, 'key': key, 'expected': expected})

    elif sid == 'E8a':
        message = payload.get('message', '') if isinstance(payload, dict) else ''
        notes['message_contains'] = E8A_MESSAGE in message
        if not notes['message_contains']:
            failed.append({'fact': 'error message wording', 'key': 'message', 'expected': E8A_MESSAGE})

    elif sid == 'E10a':
        variant_keys = sorted(payload.get('variant', {}).keys()) if isinstance(payload.get('variant'), dict) else []
        notes['variant_keys'] = variant_keys
        expected_variant_keys = sorted(['variant', 'contig', 'pos', 'maf', 'gene', 'feature',
                                        'sub_feature', 'distance_to_gene'])
        if variant_keys != expected_variant_keys:
            failed.append({'fact': 'variant dict key set', 'key': 'variant', 'expected': expected_variant_keys})
        for name, key, expected in facts:
            try:
                ok = dig(payload, key) == expected
            except (KeyError, IndexError, TypeError):
                ok = False
            if not ok:
                failed.append({'fact': name, 'key': key, 'expected': expected})

    else:
        for name, key, expected in facts:
            try:
                ok = dig(payload, key) == expected
            except (KeyError, IndexError, TypeError):
                ok = False
            if not ok:
                failed.append({'fact': name, 'key': key, 'expected': expected})

    return not failed, failed, notes


def db_digests(static_root):
    out = {}
    for path in sorted(glob.glob(os.path.join(static_root, 'study_data', '**', '*.sqlite3'), recursive=True)):
        out[os.path.relpath(path, static_root)] = sha256_file(path)
    return out


def sample_column_check(static_root):
    """Does the repository's startup schema top-up exist in the executed databases?"""
    results = {}
    for rel in ('study_data/VDJbase/db/Human/IGH/db.sqlite3',
                'study_data/Genomic/db/Human/IGH/db.sqlite3'):
        path = os.path.join(static_root, rel)
        if not os.path.exists(path):
            continue
        try:
            conn = sqlite3.connect('file:' + path + '?mode=rw', uri=True)
            columns = [row[1] for row in conn.execute('PRAGMA table_info(Sample)')]
            conn.close()
            results[rel] = 'asc_genotype' in columns if columns else None
        except sqlite3.Error as exc:
            results[rel] = 'error: %s' % exc
    return results


def madc_summary(madc_index):
    """Shape summary of the MADC index loaded at startup (no identifiers, counts only)."""
    summary = {'taxids': {}}
    try:
        for taxid, loci in madc_index.items():
            entry = {}
            if isinstance(loci, dict):
                for locus, value in loci.items():
                    entry[locus] = len(value) if hasattr(value, '__len__') else None
            summary['taxids'][str(taxid)] = entry
    except Exception as exc:  # a malformed index must not crash the probe
        summary['error'] = repr(exc)
    return summary


def run_request(client, path, params):
    url = path + ('?' + urlencode(params) if params else '')
    response = client.get(url)
    try:
        payload = json.loads(response.data)
    except (json.JSONDecodeError, UnicodeDecodeError):
        payload = {'_raw': response.data.decode('utf-8', 'replace')[:2000]}
    return response.status_code, payload


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tree', required=True, help='worktree of the revision under test')
    parser.add_argument('--static', required=True, help='static data root (DIGBY_TEST_STATIC_PATH)')
    parser.add_argument('--side', required=True, choices=['ref', 'cand'])
    parser.add_argument('--revision', required=True, help='git revision this tree is at')
    parser.add_argument('--out', required=True, help='evidence directory to write into')
    args = parser.parse_args()

    # Resolved to absolute before any chdir: the probe later changes working
    # directory to the tree being tested, and a relative --out would then resolve
    # against the wrong place.
    args.out = os.path.realpath(args.out)
    os.makedirs(args.out, exist_ok=True)
    tree = os.path.realpath(args.tree)
    static = os.path.realpath(args.static)

    # The target revision's own code and test harness must be what runs; -I above
    # keeps this script's directory out of sys.path so nothing leaks in. app.py
    # also opens schema/vdjbase-api-openapi3.yaml relative to the working
    # directory, so cwd has to be the tree being probed.
    sys.path.insert(0, tree)
    os.chdir(tree)
    os.environ['DIGBY_TEST_STATIC_PATH'] = static

    record = {
        'side': args.side,
        'revision': args.revision,
        'tree': tree,
        'static': static,
        'python': sys.version,
        'packages': {dist.metadata['Name']: dist.version
                     for dist in importlib.metadata.distributions()
                     if dist.metadata.get('Name')},
    }

    record['db_digests_pre_startup'] = db_digests(static)

    startup_log = io.StringIO()
    error = None
    with contextlib.redirect_stdout(startup_log), contextlib.redirect_stderr(startup_log), \
            warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        try:
            import tests.support
            backend = tests.support.load_app(integration=True)
        except Exception as exc:
            error = '%s: %s' % (exc.__class__.__name__, exc)

    with open(os.path.join(args.out, 'startup-%s.log' % args.side), 'w') as handle:
        handle.write(startup_log.getvalue())

    if error is not None:
        # Record post-startup state before returning: the databases may have been
        # partially mutated by the startup that failed, and the comparison report
        # needs that record to say what this side changed.
        try:
            record['db_digests_post_startup'] = db_digests(static)
            record['sample_asc_genotype_column'] = sample_column_check(static)
        except Exception as exc:
            record['post_startup_error'] = '%s: %s' % (exc.__class__.__name__, exc)
        record['madc_index_summary'] = None
        record['error'] = error
        record['status'] = 'UNVERIFIED'
        with open(os.path.join(args.out, 'probe.json'), 'w') as handle:
            json.dump(record, handle, indent=2, sort_keys=True)
            handle.write('\n')
        print('startup failed for side %s: %s' % (args.side, error), file=sys.stderr)
        return 1

    record['db_digests_post_startup'] = db_digests(static)
    record['sample_asc_genotype_column'] = sample_column_check(static)
    try:
        record['madc_index_summary'] = madc_summary(backend.madc_index)
    except AttributeError:
        record['madc_index_summary'] = None

    warning_summary = {}
    for w in caught:
        name = w.category.__name__
        entry = warning_summary.setdefault(name, {'count': 0, 'samples': []})
        entry['count'] += 1
        if len(entry['samples']) < 3:
            entry['samples'].append(str(w.message)[:200])
    record['warnings'] = warning_summary

    # load_app returns the imported `app` module; the Flask instance is its own
    # module-level attribute (identical in both probed revisions).
    client = backend.app.test_client()
    scenarios = {}
    for sid in sorted(APPROVED):
        path, params, expected_status, _facts = APPROVED[sid]
        try:
            status, payload = run_request(client, path, params)
        except Exception as exc:
            scenarios[sid] = {'path': path, 'params': params, 'error': repr(exc),
                              'status': None, 'payload_sha256': None, 'facts_ok': False,
                              'failed_facts': [{'fact': 'request error', 'key': None, 'expected': None}],
                              'notes': {}}
            with open(os.path.join(args.out, 'payload-%s.json' % sid), 'w') as handle:
                json.dump({'_error': repr(exc)}, handle, indent=2)
                handle.write('\n')
            continue

        facts_ok, failed_facts, notes = evaluate(sid, payload)
        scenarios[sid] = {
            'path': path,
            'params': params,
            'status': status,
            'expected_status': expected_status,
            'payload_sha256': canonical_sha(payload),
            'facts_ok': facts_ok,
            'failed_facts': failed_facts,
            'notes': notes,
        }
        with open(os.path.join(args.out, 'payload-%s.json' % sid), 'w') as handle:
            json.dump(payload, handle, indent=2, sort_keys=True)
            handle.write('\n')

    record['scenarios'] = scenarios
    # A startup failure already returned above, so this side reached the record path.
    record['status'] = 'RECORDED'
    with open(os.path.join(args.out, 'probe.json'), 'w') as handle:
        json.dump(record, handle, indent=2, sort_keys=True)
        handle.write('\n')

    print('side %s recorded: %d scenarios, startup log %d bytes, %d warning categories'
          % (args.side, len(scenarios), len(startup_log.getvalue()), len(warning_summary)))
    return 0


if __name__ == '__main__':
    sys.exit(main())
