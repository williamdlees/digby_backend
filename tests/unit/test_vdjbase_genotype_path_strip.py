"""The ``ds_dir`` prefix strip that stores sample genotype paths (issue #85).

``process_genotypes`` finds each sample's genotype files, then rewrites the stored values so they are
relative to ``ds_dir`` rather than absolute -- which is what downstream consumers rebuild a real file
location from:

    api/reports/download_rep_data.py:94   os.path.dirname(p1.replace('samples/', '')) joined onto the
                                          VDJBASE sample path, assuming ``p1`` starts with samples/
    db/vdjbase_igsnper.py:38              os.path.join(ds_dir, sample.genotype)

A stored absolute path makes both consumers point at a location that does not exist instead of
failing loudly, so the value has to be right for every ``ds_dir`` form the builder is ever handed --
not only the separator-rewritten one. The strip normalises separators on the stored path but not on
``ds_dir`` itself: with a backslash-using ``ds_dir`` (a Windows upload_path) or a trailing
separator, the prefix it looks for never appears in the value being edited and the rewrite silently
does nothing, leaving an absolute path behind.

Fixtures are disposable: one study, patient and sample per test on its own in-memory engine so no
session or schema state leaks between cases, plus a genotype file on disk under a temporary tree
(the only filesystem artefact ``process_genotypes`` touches). Every expectation below is derived by
hand from that stated fixture -- all are exact string comparisons with no tolerance involved, so each
case separates cleanly on whether the stored path kept its ``samples/`` prefix.

Coverage splits by what this runner can actually reach. GenotypePathStripTests drives
process_genotypes end to end for the POSIX dataset roots it can build a real tree under;
StripHelperTests covers the forms a POSIX runner cannot also glob -- ``os.path.join`` yields POSIX
separators here and no Windows drive exists to lay a directory out under, so a backslashed
``ds_dir`` matches nothing on disk and its sample is deleted before any rewrite runs. The strip's own
contract for those forms is therefore asserted directly there, and the genuine Windows stack execution
that would cover them end to end belongs in ticket #48 (Validate Windows/Linux deployment).
"""

import os
import shutil
import tempfile
import unittest

from sqlalchemy import create_engine
from sqlalchemy.orm import sessionmaker

from tests.support import load_app

# `load_app()` patches the test configuration before application modules are imported, as in every
# other unit suite; the builder needs no Flask app of its own but follows that ordering.
backend = load_app()  # noqa: F401 -- imported for its configuration patch, mirroring other suites

from db.vdjbase_airr_model import (  # noqa: E402
    DataPro, GenoDetection, Patient, Sample, SeqProtocol, Study, TissuePro)
from db.vdjbase_genotypes import _strip_ds_dir, process_genotypes  # noqa: E402
from db.vdjbase_model import Base  # noqa: E402

# reference/ambiguous_allele_names.csv is optional; an absent one yields empty name maps and leaves
# allele parsing to find_allele_or_similar's own handling, which is what this fixture exercises. The
# genotype file carries only a header because no genotyped alleles are needed to test the path rewrite.
GENOTYPE_HEADER = 'gene\tGENOTYPED_ALLELES\n'

SAMPLE_NAME = 'P_S1_S2'
STUDY_NAME = 'P'


class RepertoireDatabase:
    """A disposable in-memory database holding the one study, patient and sample a strip case needs.

    ``Sample`` carries four non-nullable foreign keys onto join rows it cannot share, so each instance
    seeds those once through its own seeding session; committed objects stay readable from the
    returned session, exactly as tests/unit/test_vdjbase_genotype_computation.py does.
    """

    #: Join models every sample must be wired to, in seed order.
    JOIN_MODELS = (DataPro, GenoDetection, SeqProtocol, TissuePro)

    def __init__(self):
        self.engine = create_engine('sqlite://')
        Base.metadata.create_all(self.engine)
        factory = sessionmaker(bind=self.engine)
        seed_session = factory()

        # Study and Patient come first because each later group needs their ids for its foreign keys;
        # Sample.patient_id is NOT NULL, so the patient row must exist before it.
        study = self._seed(seed_session, Study(study_name=STUDY_NAME))

        joins = {model.__name__: model() for model in type(self).JOIN_MODELS}
        seed_ids = {name: self._seed(seed_session, row).id for name, row in joins.items()}

        patient = self._seed(seed_session, Patient(patient_name=f'{STUDY_NAME}_S1', study_id=study.id))

        self._seed(seed_session, Sample(
            sample_name=SAMPLE_NAME, study_id=study.id, patient_id=patient.id,  # noqa: E501
            seq_protocol_id=seed_ids['SeqProtocol'], tissue_pro_id=seed_ids['TissuePro'],
            data_pro_id=seed_ids['DataPro']))
        seed_session.commit()

        # The test session reads the same committed rows; it is closed together with its engine.
        self.session = factory()

    def _seed(self, seed_session, obj):
        """Commit one object and return it, so callers can read back its generated id."""

        seed_session.add(obj)
        seed_session.flush()
        return obj

    def cleanup(self):
        """Release the seeding and reader sessions together with their engine."""

        self.session.close()
        self.engine.dispose()


class GenotypePathStripTests(unittest.TestCase):
    """Whether process_genotypes stores a ds_dir-relative genotype path for each ds_dir form."""

    def setUp(self):
        self._tmp_root = tempfile.mkdtemp(prefix='digby-issue85-')
        database = RepertoireDatabase()
        self.addCleanup(database.cleanup)
        self.session = database.session

        # The one genotype file find_genotype_files can see, under a samples/ layout keyed by the full
        # sample name (new style). Its location is relative to the dataset root below.
        self._ds_dir = os.path.join(self._tmp_root, 'ds')
        sample_dir = os.path.join(self._ds_dir, 'samples', STUDY_NAME, SAMPLE_NAME)
        os.makedirs(sample_dir)
        with open(os.path.join(sample_dir, 'tigger_geno.tsv'), 'w', encoding='utf-8') as fh:
            fh.write(GENOTYPE_HEADER)

    def tearDown(self):
        shutil.rmtree(self._tmp_root, ignore_errors=True)

    @property
    def expected_stripped_path(self):
        """The stored value the builder should write for this fixture."""

        return '/'.join(('samples', STUDY_NAME, SAMPLE_NAME, 'tigger_geno.tsv'))

    def run_strip(self, ds_dir):
        """Run process_genotypes over one dataset root and return its sample's stored genotype path."""

        # process_genotypes writes allele_audit_log.csv relative to the working directory, so keep
        # that write inside this test's own tree rather than the repository.
        previous_cwd = os.getcwd()
        try:
            os.chdir(self._tmp_root)
            process_genotypes(ds_dir, 'Human', 'IGH', self.session)
        finally:
            os.chdir(previous_cwd)

        return self.session.query(Sample).filter(Sample.sample_name == SAMPLE_NAME).one().genotype

    def test_posix_ds_dir_is_stripped_to_samples_relative(self):
        """The form that already worked before this issue: a plain POSIX dataset root."""

        self.assertEqual(self.run_strip(self._ds_dir), self.expected_stripped_path)

    def test_trailing_separator_posix_ds_dir_is_stripped_to_samples_relative(self):
        """A dataset root written with a trailing separator must lose the prefix too."""

        self.assertEqual(self.run_strip(self._ds_dir + os.sep), self.expected_stripped_path)


class StripHelperTests(unittest.TestCase):
    """The prefix strip itself, for a ds_dir form a POSIX runner cannot also glob.

    On this platform ``find_genotype_files`` can only return paths under a real directory tree, and
    no Windows-form dataset root exists to create one under: ``os.path.join`` yields POSIX separators
    here, so the backslash ``ds_dir`` a Windows deployment is handed matches nothing on disk and the
    sample is deleted before any rewrite runs. A genuine Windows stack execution belongs in ticket
    #48; what is testable from here is the strip's own contract for a ds_dir it never saw globbed.
    """

    def test_backslash_ds_dir_strips_a_backslashed_path(self):
        """find_genotype_files hands back whatever form ds_dir has, so both sides must be normalized."""

        path = r'C:\uploads\Human\IGH\data\samples\P\P_S1_S2\tigger_geno.tsv'
        ds_dir = r'C:\uploads\Human\IGH\data'
        self.assertEqual(_strip_ds_dir(path, ds_dir), 'samples/P/P_S1_S2/tigger_geno.tsv')

    def test_trailing_separator_ds_dir_strips_without_an_empty_first_segment(self):
        """A trailing separator leaves an empty segment behind unless it is stripped too."""

        path = '/data/uploads/Human/IGH/data/samples/P/P_S1_S2/tigger_geno.tsv'
        self.assertEqual(_strip_ds_dir(path, '/data/uploads/Human/IGH/data/'), 'samples/P/P_S1_S2/tigger_geno.tsv')

    def test_path_outside_ds_dir_is_left_unchanged(self):
        """Only the exact prefix is removed; a path from elsewhere must not lose its leading part."""

        path = '/elsewhere/samples/P/P_S1_S2/tigger_geno.tsv'
        self.assertEqual(_strip_ds_dir(path, '/data/uploads/Human/IGH/data'), path)
