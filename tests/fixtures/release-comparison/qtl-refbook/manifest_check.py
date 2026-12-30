"""Verify an environment satisfies a pinned requirements manifest.

Runs inside the target environment's own interpreter (`<env>/bin/python -I
manifest_check.py <requirements-file>`): reads installed distributions via
importlib.metadata and compares each `name==version` pin after pip-style name
normalization (lowercase, runs of -/_/. collapsed to a single hyphen), matching
the normalization rule recorded during stage-3 preparation (e.g. the requirement
`gitignore-parser` satisfied by the installed distribution `gitignore_parser`).

Exit codes: 0 = every pin present and version-matched; 1 = manifest unreadable or
any pin missing/mismatched. Prints counts and, on failure, the offending pins.

Usage: python -I manifest_check.py requirements.txt [expected_count]
"""
import importlib.metadata
import re
import sys


def normalize(name):
    return re.sub(r'[-_.]+', '-', name.lower())


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    path = sys.argv[1]
    expected_count = int(sys.argv[2]) if len(sys.argv) > 2 else None

    pins = {}
    with open(path) as handle:
        for line in handle:
            line = line.split('#', 1)[0].strip()
            if '==' in line:
                name, version = line.rsplit('==', 1)
                pins[normalize(name.strip())] = version.strip()

    installed = {}
    for dist in importlib.metadata.distributions():
        try:
            meta = dist.metadata
            name = meta['Name']
        except Exception:
            continue
        if name and normalize(name) not in installed:
            installed[normalize(name)] = meta['Version']

    missing = sorted(n for n in pins if n not in installed)
    mismatched = sorted((n, pins[n], installed[n]) for n in pins
                        if n in installed and installed[n] != pins[n])

    print('pins parsed: %d' % len(pins))
    if expected_count is not None and len(pins) != expected_count:
        print('EXPECTED-COUNT MISMATCH: manifest has %d pins, expected %d' % (len(pins), expected_count))
        return 1
    print('missing: %d' % len(missing))
    for n in missing:
        print('MISSING %s==%s' % (n, pins[n]))
    print('mismatched: %d' % len(mismatched))
    for n, want, got in mismatched:
        print('MISMATCH %s: wanted %s, installed %s' % (n, want, got))

    if missing or mismatched:
        return 1
    print('manifest satisfied: every pin present with the pinned version')
    return 0


if __name__ == '__main__':
    sys.exit(main())
