"""Check that the runtime dependency manifest is readable and consistently pinned."""

import re
import unittest
from collections import Counter
from pathlib import Path

from packaging import version

ROOT = Path(__file__).resolve().parents[2]
MANIFEST_PATH = ROOT / 'requirements.txt'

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


class RequirementsManifestTests(unittest.TestCase):
    """The runtime manifest is readable and contains unique, valid pins."""

    def test_manifest_is_utf8_without_byte_order_mark(self):
        """pip must be able to parse the manifest exactly as it is stored.

        A manifest saved as UTF-16 — what a Windows editor writes when it appends to a text file —
        installs nothing: pip reads garbage and fails before any dependency question is asked.
        Line endings are deliberately not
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


if __name__ == '__main__':
    unittest.main()
