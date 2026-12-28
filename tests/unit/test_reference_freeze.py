"""Keep the frozen Python 3.9 reference consistent with the dependency manifest.

Ticket 1 of [the migration plan](../../docs/python-3.14-migration.md) freezes a reproducible
source/dependency reference so that every later ticket compares behaviour against it rather
than against whatever happens to be installed at the time. These checks guard the two properties
that make such a freeze worth having:

- the manifest is in a form ``pip`` can actually read; and
- the pinned list recorded in [docs/python-3.9-reference.md](../../docs/python-3.9-reference.md)
  still equals it exactly.

A dependency change that does not update the freeze silently invalidates every comparison made
against the reference, so drift has to fail loudly instead of passing unnoticed. These tests read
committed files only; they do not install anything or depend on which environment is active.
"""

import re
import unittest
from collections import Counter
from pathlib import Path

from packaging import version

ROOT = Path(__file__).resolve().parents[2]
MANIFEST_PATH = ROOT / 'requirements.txt'
REFERENCE_DOC_PATH = ROOT / 'docs' / 'python-3.9-reference.md'

#: A comment line may follow the ``#`` with no spaces, so match it at line start only.
COMMENT_LINE = re.compile(r'^\s*#')

#: PEP 503 distribution-name characters, with optional ``[extras]``.
PUBLISH_NAME = re.compile(r'^[A-Za-z0-9_.\-]+(?:\[[^\]]*\])?$')
NORMALIZED_NAME = re.compile(r'[^a-z0-9_.\-]+')

#: ``==`` must be the only separator and the version may not contain whitespace, which pip
#: treats as an error rather than ignoring. One deliberate difference from pip: it also rejects
#: whitespace around ``==``, so both sides of the comparison keep one canonical form. Accepting
#: a spaced pin would let the recorded list and the manifest drift apart in shape alone.
PIN_LINE = re.compile(r'^([A-Za-z0-9_.\-\[\]]+)(?:\[[^\]]*\])?==(?!.*==)([^\s][^\s]*)$')

#: The documented pin list is machine-extractable, so a prose edit cannot quietly diverge.
PIN_BLOCK = re.compile(r'```pins\n(.+?)\n```', re.DOTALL)


def normalized_name(name):
    """Return the PEP 503 distribution lookup key for ``name``.

    Lowercase first, then collapse separator runs: normalizing before lowercasing turns every
    all-caps name into the same key and hides real duplicates such as PyJWT/PyYAML. Extras are
    not part of a distribution identity, so they are dropped.
    """

    return NORMALIZED_NAME.sub('-', name.split('[')[0].lower()).strip('-')


class ManifestError(ValueError):
    """Raised when requirements.txt is not a usable pinned manifest."""


def parse_manifest(text, path=MANIFEST_PATH):
    """Return ``(display_name, version)`` pairs in file order, rejecting unusable lines.

    Blank and comment lines are skipped so a future manifest edit that adds documentation does
    not break this check for reasons unrelated to reproducibility.
    """

    pins = []
    for line_number, line in enumerate(text.splitlines(), start=1):
        if not line.strip() or COMMENT_LINE.match(line):
            continue
        match = PIN_LINE.match(line.strip())
        if match is None:
            raise ManifestError(
                f'{path.name}:{line_number} is not a pinned requirement line: {line.strip()!r}')
        name, release = match.groups()
        if not PUBLISH_NAME.fullmatch(name):
            raise ManifestError(f'{path.name}:{line_number} has an invalid distribution name: {name!r}')
        try:
            version.parse(release)
        except version.InvalidVersion as error:
            raise ManifestError(
                f'{path.name}:{line_number} does not pin a valid version for {name}: {error}') from error
        pins.append((name, release))
    return pins


def documented_pins(doc_text):
    """Return the ``(display_name, version)`` pairs listed in the reference document.

    Both sides of the comparison are parsed with ``PIN_LINE``, so a prose edit cannot move one list
    without the other changing meaning too.
    """

    match = PIN_BLOCK.search(doc_text)
    if match is None:
        raise ManifestError(f'{REFERENCE_DOC_PATH.name} contains no "```pins" block')
    pins, malformed = [], []
    for line in [line.strip() for line in match.group(1).splitlines() if line.strip()]:
        found = PIN_LINE.match(line)
        if found is None:
            malformed.append(line)
        else:
            pins.append(found.groups())
    if malformed:
        raise ManifestError(
            f'{REFERENCE_DOC_PATH.name} pin block has {len(malformed)} malformed lines, '
            f'for example {malformed[0]!r}')
    return pins


def describe_difference(expected, actual):
    """Render the first few mismatched pins so a failure says what to fix."""

    expected_by_name = {normalized_name(name): (name, release) for name, release in expected}
    actual_by_name = {normalized_name(name): (name, release) for name, release in actual}
    differences = [key for key in sorted(set(expected_by_name) | set(actual_by_name))
                   if expected_by_name.get(key) != actual_by_name.get(key)]
    return '\n'.join(
        f'  {key}: {expected_by_name.get(key) or "(absent)"} vs '
        f'{actual_by_name.get(key) or "(absent)"}' for key in differences[:5])


class ReferenceFreezeTests(unittest.TestCase):
    """The committed freeze is readable by pip and matches requirements.txt."""

    def test_manifest_is_utf8_without_byte_order_mark(self):
        """pip must be able to parse the manifest exactly as it is stored.

        A manifest saved as UTF-16 — what a Windows editor writes when it appends to a text file —
        installs nothing: pip reads garbage and fails before any dependency question is asked, so
        the reference cannot be reproduced from that state. Line endings are deliberately not
        checked here: they are decided by git's filter configuration for each checkout, not by what
        this repository commits, so asserting them would test the working copy rather than the
        manifest.
        """

        raw = MANIFEST_PATH.read_bytes()
        try:
            raw.decode('utf-8')
        except UnicodeDecodeError as error:
            raise AssertionError(f'{MANIFEST_PATH.name} is not UTF-8: {error}') from error
        self.assertFalse(raw.startswith(b'\xff\xfe') or raw.startswith(b'\xfe\xff'),
                         f'{MANIFEST_PATH.name} has a byte-order mark; pip cannot parse it')

    def test_manifest_pins_are_valid_and_unique(self):
        """Every line must be an installable pin, with no duplicate distribution name."""

        pins = parse_manifest(MANIFEST_PATH.read_text(encoding='utf-8'))
        self.assertTrue(pins, f'{MANIFEST_PATH.name} contains no pinned requirements')
        occurrences = Counter(normalized_name(name) for name, _ in pins)
        duplicates = sorted(key for key, count in occurrences.items() if count > 1)
        self.assertFalse(duplicates, f'duplicate distribution names: {duplicates}')

    def test_documented_pin_record_matches_manifest(self):
        """The reference document lists exactly the manifest's pins.

        This is the drift guard: change a pin without updating docs/python-3.9-reference.md and
        the recorded comparison baseline no longer describes this revision, while still looking
        authoritative.
        """

        expected = parse_manifest(MANIFEST_PATH.read_text(encoding='utf-8'))
        actual = documented_pins(REFERENCE_DOC_PATH.read_text(encoding='utf-8'))
        self.assertEqual(sorted(expected), sorted(actual),
                         'the pinned list in the reference document does not match requirements.txt:\n'
                         + describe_difference(expected, actual))


if __name__ == '__main__':
    unittest.main()
