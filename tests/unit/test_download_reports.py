"""Registered download report contract.

Issue #38 (python-314-regression-buildout, ticket 11): prove that both registered download reports
deliver the selected metadata, files and sequences by calling run() directly against in-memory
databases seeded through the real models — real sample selection, real filter application, real file
collection and real CSV/ZIP/FASTA writing — with no mocked computation output. api/reports/reports.json
decides what is in scope (see tests/unit/test_report_scope.py); this module resolves both download
entries from the live catalogue and exercises them, so a report added to or dropped from reports.json
cannot drift past the suite silently. Unregistered implementations and the legacy runner stay out of
scope per tests/README.md.

Hand-derived fixtures (species 'Human', chain 'IGH'):

Repertoire dataset holds one study (DIGBY_STUDY), one patient (P_S1) and a set of samples whose file
columns are what the 'Sample files' branch reads back from disk:

    S001  genotype='samples/S001/genotypes.tsv.gz', igsnper_plot_path=None
    S002  genotype=None,                            igsnper_plot_path=None

The directory actually walked is derived from the stored value: a leading 'samples/' component is
stripped, and what is left joins onto STATIC_PATH/study_data/VDJbase/samples/<species>/<dataset>, which
is where the member name then loses that prefix too. So the recorded tree sits at
.../Human/<dataset>/S001/ and its members are named '<dataset>/S001/genotypes.tsv.gz'. The on-disk tree,
not the recorded value alone, decides membership: a recorded path with no file on disk contributes no
member, and files that exist but were never recorded are picked up anyway by the directory walk.

    REP_SEQ   = 'GGTCAGT.AGCTACCAAGCGTTGT.CCATCAGAAGCCCCA'   (recorded with dot gap markers)
    UNGPED_SEQ = 'GGTCAGTAGCTACCAAGCGTTGTCCATCAGAAGCCCCA'     (what the ungapped export must emit)

The ungapped value is spelled out as an independent literal rather than derived by removing dots at
read time, so a report that stripped a dot from the wrong place would still fail. A second allele is
seeded with no dots at all, which both exports must leave untouched — that is what makes the two
choices differ only where they should.

Genomic dataset holds the same study and subject P_G1 with one sample:

    G001  annotation_path='samples_G001/annotation.csv'

which find_genomic_samples() rewrites into a STATIC_LINK URL under study_data/Genomic/samples/<species>/
<dataset>, and download_gen_data's 'Sample files' branch turns back into a path under STATIC_PATH. A
recorded value has to survive that round trip for the sample's annotation file to be archived at all.
Reference sequences carry two FASTA columns whose contents deliberately differ, because the gapped and
ungapped choices read *different* columns and identical content in both would not detect a mix-up:

    IGHV3-5*01   sequence='ACGTAAAA'   gapped_sequence='A.GCTACA.AAAA'

No tolerances are used anywhere: every value these reports emits is a string, so all assertions are
exact comparisons. The only counts asserted arithmetically are the two declared-header lengths; every
other count is an exact list comparison (membership and order included), because a report's archive or
row set is not something to average out.

Findings surfaced while deriving these cases. Issue #38 verifies registered behaviour only, so each fix
belongs to an issue of its own; items 1, 2, 4, 5 and 6 have since been fixed (#96, #97, #99, #100, #101),
the rest were left for their own issues:

  1. api/vdjbase/vdjbase.py::find_vdjbase_sequences carried a live ``breakpoint()`` that fired only when
     a sequence filter had no 'field' entry. Every filter the API can send carries one, so this suite
     never reached it; filed as issue #96 and fixed there rather than pinned as contract, because
     asserting on the reachability of a debugging statement would be pinning nothing.
  2. The genomic 'Sample files' branch raised KeyError('sample_id') when no selected sample had an
     annotation path: its ZIP query selected Sample.annotation_path only, while find_genomic_samples then
     indexed r['sample_id'] for the log line it could not produce. Filed as issue #97 and fixed there;
     test_a_selection_with_no_annotation_paths_still_exports_the_reference_tree now pins the repaired
     branch rather than leaving the crash unpinned.
  3. The repertoire 'Sample files' branch archives an iGSNPer plot stored inside the genotype
     directory twice — once by the directory walk and again as its own member, so zipfile emits a
     'Duplicate name' warning and the archive holds two identical entries. Filed as issue #98; pinned
     here at reference behaviour by test_a_plot_inside_the_genotype_directory_is_archived_twice, since
     a deduplication fix is a product decision rather than something this ticket should take.
  4. Sample selection narrowed repertoire metadata but not repertoire sequence rows: find_sequences recovered
     its dataset list from the selected samples only, so which alleles came back depended on datasets and
     filters alone and never on how many samples were ticked; the genomic branch did the same through
     find_genomic_sequences. Filed as issue #99 and fixed there (item 4 is one behaviour seen in two reports):
     both reports now group their selection by dataset and pass the names into the finder, which narrows the
     sequence query to what a selected sample actually carries.
  5. Genomic 'Sample info' declares a dataset column that repertoire 'Sample info' does not, although
     both reports resolve datasets from the same selection. Filed as issue #100 and fixed there: neither
     Sample model carries a dataset column, so find_genomic_samples sets it per row set and this branch now
     appends the name it queried under rather than leaving the client one column short on the same concept.
  6. Repertoire 'Sample info' and 'Sample files' read no filter at all while their genomic siblings pass
     params['filters'] into find_genomic_samples for both choices, so a download returned every selected
     sample's rows and files whatever filter state the caller sent. Filed as issue #101 and fixed there:
     find_vdjbase_samples gained an optional ``selected_samples`` mapping — the same narrowing issue #99
     gave the sequence finders — and both branches resolve their names through it before querying rows or
     archives.

STATIC_PATH points at this suite's temporary directory in unit mode, so the glob, the zipfile walk and
the member contents all run against real files rather than mocks. That directory is shared by every
case in the module, so cases that read the filesystem use their own loci; test_two_loci_do_not_share_static_files
asserts the separation instead of relying on it.

The reports read app.vdjbase_dbs / app.genomic_dbs by name at import time, so a case mutates those
shared dicts and restores them afterwards rather than patching one module's binding (a replaced binding
would not reach a function's own copy of the name). Providers also expose ``session`` because
api.genomic.genomic's sample queries go through it; engines are disposed after every case.
"""

import csv
import inspect
import json
import os
import posixpath
import unittest
import warnings
import zipfile
from pathlib import Path

from Bio.SeqIO import parse as seq_parse
from sqlalchemy import create_engine
from sqlalchemy.orm import sessionmaker
from werkzeug.exceptions import BadRequest

ROOT = Path(__file__).resolve().parents[2]

from tests.support import load_app  # noqa: E402

backend = load_app()

import importlib  # noqa: E402

from api.reports import download_gen_data, download_rep_data  # noqa: E402
from db.genomic_airr_model import DataPro as GenomicDataPro, Patient as GenomicPatient  # noqa: E402
from db.genomic_airr_model import Sample as GenomicSample, SeqProtocol as GenomicSeqProtocol  # noqa: E402
from db.genomic_airr_model import Study as GenomicStudy, TissuePro as GenomicTissuePro  # noqa: E402
from db.genomic_api_query_filters import genomic_sample_filters  # noqa: E402
from db.genomic_db import Base as GenomicBase, Feature, Gene as GenomicGene  # noqa: E402
from db.genomic_db import SampleSequence as GenomicSampleSequence, Sequence as GenomicSequence  # noqa: E402
from db.genomic_db import SequenceFeature  # noqa: E402
from db.vdjbase_airr_model import DataPro, GenoDetection as RepertoireGenoDetection, Patient, Sample, \
    SeqProtocol, Study, TissuePro  # noqa: E402
from db.vdjbase_api_query_filters import sample_info_filters  # noqa: E402
from db.vdjbase_model import Allele, AllelesSample, Base as RepertoireBase, Gene  # noqa: E402

#: The species every download choice is exercised against. It is also the prefix download_gen_data requires
#: on reference files it archives: the branch globs '<species>*.fasta' and '<species>*.gff3', so a file
#: whose name does not start with the species is invisible to that export.
SPECIES = 'Human'

#: The four download choices api/reports/reports.json declares for both reports, in registry order.
DECLARED_CHOICES = ('Sample info (CSV)', 'Sample files (ZIP)', 'Gapped sequences (FASTA)',
                    'Ungapped sequences (FASTA)')

#: The artefact extension each declared choice must produce, keyed by choice. Both dispatch suites assert
#: against it, so adding or renaming a choice is one edit here rather than two per report.
ARTEFACT_SUFFIXES = {'Sample info (CSV)': '.csv', 'Sample files (ZIP)': '.zip',
                     'Gapped sequences (FASTA)': '.fasta', 'Ungapped sequences (FASTA)': '.fasta'}

GENE_NAME = 'IGHV3-5'
OTHER_GENE_NAME = 'IGHV9-9'
GENE_TYPE = 'V'
FAMILY = 'IGHV'

REP_SEQ = 'GGTCAGT.AGCTACCAAGCGTTGT.CCATCAGAAGCCCCA'          # recorded with dot gap markers
UNGPED_SEQ = 'GGTCAGTAGCTACCAAGCGTTGTCCATCAGAAGCCCCA'         # what the ungapped export must emit
PLAIN_SEQ = 'CCCCBBBBBBCC'                                      # no dots: both exports leave it alone

GENOMIC_SEQ = 'ACGTAAAA'
GENOMIC_GAPPED_SEQ = 'A.GCTACA.AAAA'

#: The annotation file genomic samples record and the 'Sample files' branch archives, relative to the
#: dataset's sample directory. Cases that need a real file on disk write this one name; cases that only
#: seed metadata use it too, so one fixture concept has one spelling here.
ANNOTATION_FILE = 'samples_G001/annotation.csv'

#: One allele under the report's default gene and one under a second gene: the cases that need two rows
#: seed this set rather than a hand-written dict, so every such case agrees on what the second allele is.
TWO_REPERTOIRE_ALLELES = {'IGHV3-5*01': (GENE_NAME, REP_SEQ), 'IGHV9-9*01': (OTHER_GENE_NAME, PLAIN_SEQ)}
TWO_GENOMIC_ALLELES = {'IGHV3-5*01': (GENE_NAME, GENOMIC_SEQ, GENOMIC_GAPPED_SEQ),
                       'IGHV9-9*01': (OTHER_GENE_NAME, PLAIN_SEQ, 'C.CCCC.CCCCCC')}


# --------------------------------------------------------------------- seeding helpers ------------


def seed_repertoire_samples(db, subject, samples):
    """Wire one study, patient and set of repertoire samples; returns {sample_name: Sample}.

    ``samples`` maps a sample name to the extra Sample column values it carries, which is what the
    'Sample files' branch reads back. Pass {} for no file paths — see the module docstring for why that
    matters on disk as well as in the database. Column values must be passed here rather than assigned
    afterwards; mutating a seeded row and committing does not persist in this fixture.
    """

    study_row = db.seed(Study(study_name='DIGBY_STUDY'))
    patient_row = db.seed(Patient(patient_name=subject, study_id=study_row.id))
    join_ids = db.join_ids

    rows = {}
    for name, columns in samples.items():
        common = dict(id=None, sample_name=name, study_id=study_row.id, patient_id=patient_row.id,
                      geno_detection_id=join_ids['geno_detection'], seq_protocol_id=join_ids['seq_protocol'],
                      tissue_pro_id=join_ids['tissue_pro'], data_pro_id=join_ids['data_pro'])
        common.update(columns)
        rows[name] = db.seed(Sample(**common))
    return rows


def seed_genomic_samples(db, subject, samples):
    """The genomic equivalent: separate model classes and no geno_detection column on Sample."""

    study_row = db.seed(GenomicStudy(study_name='DIGBY_STUDY'))
    patient_row = db.seed(GenomicPatient(patient_name=subject, study_id=study_row.id))
    join_ids = db.join_ids

    rows = {}
    for name, columns in samples.items():
        common = dict(id=None, sample_name=name, study_id=study_row.id, patient_id=patient_row.id,
                      seq_protocol_id=join_ids['seq_protocol'], tissue_pro_id=join_ids['tissue_pro'],
                      data_pro_id=join_ids['data_pro'])
        common.update(columns)
        rows[name] = db.seed(GenomicSample(**common))
    return rows


def seed_allele(db, gene_name, allele_name, sequence):
    """Seed a repertoire Gene and its Allele; returns (Gene row, Allele row)."""

    gene_row = db.seed(Gene(name=gene_name, type=GENE_TYPE, family=FAMILY, species='Homo sapiens',
                            pseudo_gene=False))
    allele_row = db.seed(Allele(name=allele_name, pipeline_name='', seq_len=str(len(sequence)), similar='',
                                appears=1, gene_id=gene_row.id, is_single_allele=True, low_confidence=False,
                                novel=False, seq=sequence, max_kdiff=0))
    return gene_row, allele_row


def link_allele(db, allele_row, sample_row):
    """Attach one allele measurement to a repertoire sample through AllelesSample."""

    db.seed(AllelesSample(allele_id=allele_row.id, sample_id=sample_row.id, patient_id=sample_row.patient_id,
                          hap='geno', kdiff=0.0, count=10, freq_by_clone=2, freq_by_seq=3, total_count=50))


def seed_alleles_for(db, sample_row, alleles):
    """Seed ``{allele name: (gene name, sequence)}`` and link every one of them to a repertoire sample.

    Returns the names in seed order, which is also the order find_vdjbase_sequences emits them — the
    reports carry no ORDER BY on this query, so ordering is asserted from insertion order deliberately.
    """

    for allele_name, (gene_name, sequence) in alleles.items():
        _, allele_row = seed_allele(db, gene_name, allele_name, sequence)
        link_allele(db, allele_row, sample_row)
    return list(alleles.keys())


def seed_reference_sequence(db, gene_name, allele_name, ungapped, gapped):
    """Seed one genomic reference Sequence plus the Feature/SequenceFeature pair it needs.

    find_genomic_sequences inner-joins Gene with SequenceFeature and Feature, so a sequence without that
    pair is invisible no matter which sample is linked to it; both columns are seeded here because the
    gapped and ungapped choices read different ones.
    """

    gene_row = db.seed(GenomicGene(name=gene_name, type=GENE_TYPE, family=FAMILY))
    sequence_row = db.seed(GenomicSequence(name=allele_name, imgt_name=allele_name, type='REGION',
                                           functional='Functional', novel=False, sequence=ungapped,
                                           gapped_sequence=gapped, gene_id=gene_row.id))
    feature_row = db.seed(Feature(name=gene_name))
    db.seed(SequenceFeature(feature_id=feature_row.id, sequence_id=sequence_row.id))
    return sequence_row


def seed_alleles_for_genomic(db, sample_row, alleles):
    """The genomic analogue of seed_alleles_for; returns the names in seed order."""

    for allele_name, (gene_name, ungapped, gapped) in alleles.items():
        db.seed(GenomicSampleSequence(sample_id=sample_row.id, sequence_id=seed_reference_sequence(
            db, gene_name, allele_name, ungapped, gapped).id))
    return list(alleles.keys())


def write_file(path, content):
    """Create one file on disk under STATIC_PATH and return its path."""

    os.makedirs(os.path.dirname(str(path)), exist_ok=True)
    with open(str(path), 'w') as fo:
        fo.write(content)
    return Path(path)


def genomic_sample_tree(locus):
    """Path components of one genomic dataset's sample tree, relative to STATIC_PATH or STATIC_LINK.

    download_gen_data globs that tree on disk and find_genomic_samples rewrites a recorded annotation_path
    into a STATIC_LINK URL under it, so archive members, the exported column value and the directory walk
    all name the same place. One function states it, rather than each case retyping the components.
    """

    return ('study_data', 'Genomic', 'samples', SPECIES, locus)


def static_genomic_samples_root(locus):
    """The directory download_gen_data globs for a species' reference tree."""

    return Path(backend.app.config['STATIC_PATH'], *genomic_sample_tree(locus))


# --------------------------------------------------------------------------- providers ------------


class InMemoryDatabase:
    """Stand-in for the deployed content provider each download report consumes.

    One engine per instance owns a private in-memory SQLite database created from the shared model
    metadata; get_session() hands out sessions bound to it, matching the ContentProvider contract. Rows
    are seeded through one long-lived session so committed objects stay readable afterwards.
    """

    #: Join models whose single row every sample must be wired to, in seed order.
    JOIN_MODELS = ()

    def __init__(self, base):
        self.engine = create_engine('sqlite://')
        base.metadata.create_all(self.engine)
        self._session_factory = sessionmaker(bind=self.engine)
        # One long-lived seeding session keeps committed objects readable afterwards.
        self._seed_session = self._session_factory()
        self._join_row_ids = None

    def get_session(self):
        return self._session_factory()

    def seed(self, obj):
        """Commit one object into the private database and return it."""

        self._seed_session.add(obj)
        self._seed_session.commit()
        return obj

    @property
    def join_ids(self):
        """The single set of join rows every sample must be wired to; seeded on first use.

        Shared rather than per-sample, because both report paths cross-join them without an ON clause and
        a second copy would multiply every row they read.
        """

        if self._join_row_ids is None:
            self._join_row_ids = {row.__table__.name: row.id for row in
                                  (self.seed(model()) for model in type(self).JOIN_MODELS)}
        return dict(self._join_row_ids)


class RepertoireProvider(InMemoryDatabase):
    """A repertoire dataset provider; samples wire to the join rows Sample requires.

    geno_detection is optional here and unread by either download report, so a sample can be seeded
    without one and still exercise the metadata and file branches end to end. A long-lived session is
    exposed for reading seeded rows back, matching what GenomicProvider offers.
    """

    JOIN_MODELS = (RepertoireGenoDetection, SeqProtocol, TissuePro, DataPro)

    def __init__(self):
        super().__init__(RepertoireBase)
        self.session = self._session_factory()


class GenomicProvider(InMemoryDatabase):
    """The genomic equivalent: separate model classes, and no geno_detection column on Sample.

    api.genomic.genomic reaches sample rows through ``db.session`` rather than get_session(), so this
    provider also exposes one — without it find_genomic_samples would fail on an attribute the deployed
    content provider provides, and the case would never exercise production query code.
    """

    JOIN_MODELS = (GenomicSeqProtocol, GenomicTissuePro, GenomicDataPro)

    def __init__(self):
        super().__init__(GenomicBase)
        self.session = self._session_factory()


# ----------------------------------------------------------------------------- fixture ------------


class DownloadReportFixture(unittest.TestCase):
    """Shared case fixture: per-case provider registry, static file tree and artefact readers."""

    def setUp(self):
        self._databases = []
        self._original_vdjbase_dbs = dict(backend.vdjbase_dbs)
        self._original_genomic_dbs = dict(backend.genomic_dbs)

    def tearDown(self):
        for database in self._databases:
            database.engine.dispose()
        backend.vdjbase_dbs.clear()
        backend.vdjbase_dbs.update(self._original_vdjbase_dbs)
        backend.genomic_dbs.clear()
        backend.genomic_dbs.update(self._original_genomic_dbs)

    def make_database(self, factory):
        """Create one provider and register its engine for disposal after the case."""

        database = factory()
        self._databases.append(database)
        return database

    def register_repertoire_database(self, locus='IGH'):
        """Create a repertoire provider and register it under Human.<locus>; returns the database.

        Cases that seed alleles directly rather than through a dataset helper need this back, since seeding
        goes through the provider's own session and nothing else in the fixture can hand it out.
        """

        database = self.make_database(RepertoireProvider)
        backend.vdjbase_dbs.setdefault('Human', {})[locus] = database
        return database

    def register_genomic_database(self, locus='IGH'):
        """The genomic equivalent, keyed the same way under backend.genomic_dbs."""

        database = self.make_database(GenomicProvider)
        backend.genomic_dbs.setdefault('Human', {})[locus] = database
        return database

    def repertoire_dataset(self, locus='IGH', subject='P_S1', samples=None):
        """Register a repertoire provider under Human.<locus> with one study's samples.

        ``samples`` maps a sample name to the file-column kwargs that sample carries; it must be passed
        explicitly so a case reads as data rather than as magic defaults shared with unrelated ones.
        """

        if samples is None:
            raise ValueError('samples must map sample names to column kwargs')
        return seed_repertoire_samples(self.register_repertoire_database(locus), subject, samples)

    def genomic_dataset(self, locus='IGH', subject='P_G1', samples=None):
        """The genomic equivalent of repertoire_dataset."""

        if samples is None:
            raise ValueError('samples must map sample names to column kwargs')
        return seed_genomic_samples(self.register_genomic_database(locus), subject, samples)

    def repertoire_alleles(self, db, sample_name, alleles):
        """Seed and link ``{allele name: (gene name, sequence)}`` to one repertoire sample."""

        return seed_alleles_for(db, self.sample_row(db, Sample, sample_name), alleles)

    def genomic_alleles(self, db, sample_name, alleles):
        """Seed and link ``{allele name: (gene name, ungapped, gapped)}`` to one genomic sample."""

        return seed_alleles_for_genomic(db, self.sample_row(db, GenomicSample, sample_name), alleles)

    @staticmethod
    def seed_reference_files(locus):
        """Write the reference files download_gen_data globs for a locus; returns their root.

        Both kinds of file are written because each needs its own name, and both must start with SPECIES:
        the branch searches '<species>*.fasta' and '<species>*.gff3', so anything else is invisible.
        """

        base = static_genomic_samples_root(locus)
        write_file(base / f'{SPECIES}_ref.fasta', 'ref')
        write_file(base / f'{SPECIES}_ref.gff3', 'gff')
        return base

    @staticmethod
    def selection(dataset, *sample_names):
        """The per-sample dicts run() expects: every one carries the dataset it was resolved from."""

        return [{'sample_name': name, 'dataset': dataset} for name in sample_names]

    @staticmethod
    def sample_row(database, model_class, sample_name):
        """Read back a seeded sample row through the provider's long-lived seeding session.

        Providers are created here, so callers pass the class they seeded; reading back through get_session()
        would hand out a different identity map than the one that committed these rows.
        """

        return database.session.query(model_class).filter_by(sample_name=sample_name).one()

    # -- artefact readers: everything below reads a file the report actually wrote, never a mock ----

    def artefact_path(self, result):
        """The on-disk path of the file this run wrote; send_report's url carries only its name."""

        return Path(backend.app.config['OUTPUT_PATH']) / os.path.basename(result['url'])

    @staticmethod
    def csv_rows(path):
        """Read a report-written CSV back as rows of exact strings, with no field coerced."""

        with open(str(path), newline='') as fo:
            reader = csv.DictReader(fo)
            return [dict(row) for row in reader]

    @staticmethod
    def zip_members(path):
        """The member names a run's archive holds, sorted so ordering is never asserted on."""

        with zipfile.ZipFile(str(path)) as fo:
            return sorted(fo.namelist())

    @staticmethod
    def zip_member_content(path, name):
        """One archive member read back as text; utf-8 is what the report writes."""

        with zipfile.ZipFile(str(path)) as fo:
            return fo.read(name).decode('utf-8')

    @staticmethod
    def fasta_records(path):
        """[(id, sequence)] in file order, straight from Biopython's parser.

        The description field is dropped rather than asserted on: this Biopython copies the whole header
        line into it, so every record carries a description identical to its id and no assertion could tell
        a stray description from none. What a client reads back through this parser is therefore the pair of
        fields below, which is also what the report means to write.
        """

        with open(str(path)) as fo:
            return [(record.id, str(record.seq)) for record in seq_parse(fo, 'fasta')]


# --------------------------------------------------------------------------- Registry ------------


class RegistryResolutionTests(unittest.TestCase):
    """Membership, declared choices and dispatch wiring, straight from reports.json."""

    def registry(self):
        with open(ROOT / 'api' / 'reports' / 'reports.json') as fo:
            return json.load(fo)['reports']

    def test_both_download_reports_are_registered_with_the_file_format(self):
        # The one declared format is the only one either report can serve; anything else is a client bug.
        reports = self.registry()
        for name in ('download_rep_data', 'download_gen_data'):
            self.assertIn(name, reports)
            self.assertEqual(reports[name]['format'], ['file'])

    def test_download_choices_come_from_the_registry(self):
        # A choice the registry does not declare cannot be sent by the UI, and one a report handles but
        # it does not list is unreachable; both must show up here as failures rather than pass silently.
        reports = self.registry()
        for name in ('download_rep_data', 'download_gen_data'):
            params = reports[name]['params']
            with self.subTest(report=name):
                self.assertEqual(len(params), 1, f'{name} declares {len(params)} parameters')
                self.assertEqual([p['id'] for p in params], ['type'])
                self.assertEqual(reports[name]['title'], 'Download Data')
                self.assertEqual(params[0]['type'], 'select')
                self.assertEqual(params[0]['label'], 'Download')
                self.assertEqual(params[0]['options'], list(DECLARED_CHOICES))

    def test_registered_names_resolve_to_real_report_modules(self):
        # importlib must hand back the same module object this file imported, or the catalogue and the
        # code under test are not looking at each other.
        for name, module in (('download_rep_data', download_rep_data),
                             ('download_gen_data', download_gen_data)):
            self.assertIs(importlib.import_module(f'api.reports.{name}'), module)

    def test_run_signatures_match_the_celery_dispatch_contract(self):
        # extensions.run_report imports api.reports.<name> and calls
        # runner.run(format, species, genomic_datasets, genomic_samples, rep_datasets, rep_samples, params).
        expected = ['format', 'species', 'genomic_datasets', 'genomic_samples', 'rep_datasets',
                    'rep_samples', 'params']
        for module in (download_rep_data, download_gen_data):
            self.assertEqual(list(inspect.signature(module.run).parameters), expected)


# ----------------------------------------------------------------- repertoire dispatch ------------


class RepertoireDispatchTests(DownloadReportFixture):
    """Every choice the registry declares for download_rep_data produces a real artefact."""

    def seed_dataset(self, locus='IGH'):
        database = self.register_repertoire_database(locus)
        samples = seed_repertoire_samples(database, 'P_S1', {'S001': {}})
        self.repertoire_alleles(database, 'S001', {'IGHV3-5*01': (GENE_NAME, REP_SEQ)})
        return samples

    def export_choice(self, choice):
        """Run one declared choice against a fully populated repertoire dataset.

        Named rather than ``run``: TestCase.run is what __call__ delegates to, so shadowing it would replace
        setUp and the test method with this helper instead of extending them.
        """

        self.seed_dataset()
        return download_rep_data.run('file', 'Human', [], [], ['IGH'], self.selection('IGH', 'S001'),
                                     {'type': choice, 'filters': []})

    def test_every_declared_choice_produces_an_artefact(self):
        # The registry's choices are the only ones a client can send, so all four must be servable.
        for choice in DECLARED_CHOICES:
            with self.subTest(choice=choice):
                result = self.export_choice(choice)
                self.assertEqual(result['status'], 'ok')
                self.assertTrue(self.artefact_path(result).exists())

    def test_the_artefact_extension_matches_the_declared_choice(self):
        # The registry says CSV/ZIP/FASTA; the written file must be of that kind, not merely have an
        # extension picked for it.
        for choice in DECLARED_CHOICES:
            with self.subTest(choice=choice):
                path = self.artefact_path(self.export_choice(choice))
                self.assertEqual(path.suffix, ARTEFACT_SUFFIXES[choice], choice)

    def test_an_unsupported_choice_is_rejected_before_anything_is_written(self):
        # A label outside the four declared choices must fail cleanly and leave no artefact behind, or a
        # typo'd choice would silently emit whichever branch happened to match a substring.
        self.repertoire_dataset('IGH_UNSUPPORTED', samples={'S001': {}})
        before = set(os.listdir(backend.app.config['OUTPUT_PATH']))
        with self.assertRaises(BadRequest) as ctx:
            download_rep_data.run('file', 'Human', [], [], ['IGH_UNSUPPORTED'], self.selection('IGH_UNSUPPORTED', 'S001'),
                                  {'type': 'Something else entirely', 'filters': []})
        self.assertEqual(ctx.exception.description, 'No output from report')
        self.assertEqual(set(os.listdir(backend.app.config['OUTPUT_PATH'])), before)

    def test_no_samples_selected_is_rejected(self):
        # The samples argument is what the API resolved; an empty one means nothing was ever ticked and
        # no dataset lookup, file walk or sequence query should run against it.
        self.repertoire_dataset('IGH_NO_SAMPLES', samples={'S001': {}})
        with self.assertRaises(BadRequest) as ctx:
            download_rep_data.run('file', 'Human', [], [], ['IGH_NO_SAMPLES'], [],
                                  {'type': 'Sample info (CSV)', 'filters': []})
        self.assertEqual(ctx.exception.description, 'No repertoire-derived genotypes were selected.')


# --------------------------------------------------------- repertoire sample metadata ------------


class RepertoireSampleInfoTests(DownloadReportFixture):
    """The 'Sample info (CSV)' choice writes one row per dataset chunk, not per sample."""

    def expected_headers(self):
        """Every declared column with a model behind it; those are the ones queried.

        dataset is not among them -- it is declared without a model, so the report appends the value it holds
        rather than querying one (issue #100). test_header_row_is_the_declared_column_set states the pair.
        """

        return [name for name, filter in sample_info_filters.items() if filter['model'] is not None]

    def export(self, locus='IGH_GEN_INFO', columns=None, subject='P_S1'):
        """Write the 'Sample info' CSV for one sample of a fresh repertoire dataset."""

        self.repertoire_dataset(locus, subject=subject, samples=columns or {'S001': {}})
        result = download_rep_data.run('file', 'Human', [], [], [locus], self.selection(locus, 'S001'),
                                       {'type': 'Sample info (CSV)', 'filters': []})
        path = self.artefact_path(result)
        return path, self.csv_rows(path)

    def test_header_row_is_the_declared_column_set(self):
        path, rows = self.export('IGH_GEN_INFO_HEADER')
        header_row = list(rows[0].keys())
        # Derived, not hardcoded: both sides read the same filter dictionary, so this fails when a column is
        # added or dropped and nowhere else does. dataset carries no 'model' entry (issue #100), so it is
        # appended after the queried set rather than dropped with it; the literal count below then notices a
        # column quietly gaining or losing its gate, which moves both halves together.
        self.assertEqual(header_row, self.expected_headers() + ['dataset'])
        self.assertEqual(len(header_row), 142)

    def test_only_the_wired_metadata_columns_are_populated(self):
        # A case that seeds nothing beyond the sample's own name and its subject's patient/study rows must
        # not report values for columns it never recorded — an empty cell is not a fabricated one. dataset is
        # the exception: it names the dataset this branch queried rather than a value the sample recorded.
        locus = 'IGH_GEN_INFO_WIRED'
        path, rows = self.export(locus)
        populated = {key: value for key, value in rows[0].items() if value not in ('', None)}
        self.assertEqual(populated, {'sample_name': 'S001', 'patient_name': 'P_S1',
                                     'study_name': 'DIGBY_STUDY', 'dataset': locus})

    def test_the_dataset_column_names_the_dataset_each_row_came_from(self):
        # Issue #100: find_vdjbase_samples sets dataset on repertoire rows and the genomic report exports it as
        # a column of its metadata, so this branch appends that column too. Two datasets are seeded and all
        # three samples ticked; every row must name the dataset it was queried under rather than none or its
        # sibling's, since a client lines the two reports' rows up by dataset. The concept is declared by both
        # filter dictionaries, which is why it belongs to both exports.
        self.repertoire_dataset('IGH_GEN_INFO_DATASET_A', samples={'S001': {}, 'S002': {}})
        self.repertoire_dataset('IGH_GEN_INFO_DATASET_B', samples={'S003': {}})
        result = download_rep_data.run(
            'file', 'Human', [], [], ['IGH_GEN_INFO_DATASET_A', 'IGH_GEN_INFO_DATASET_B'],
            self.selection('IGH_GEN_INFO_DATASET_A', 'S001', 'S002') +
            self.selection('IGH_GEN_INFO_DATASET_B', 'S003'),
            {'type': 'Sample info (CSV)', 'filters': []})
        rows = self.csv_rows(self.artefact_path(result))
        self.assertEqual([(row['sample_name'], row['dataset']) for row in rows],
                         [('S001', 'IGH_GEN_INFO_DATASET_A'), ('S002', 'IGH_GEN_INFO_DATASET_A'),
                          ('S003', 'IGH_GEN_INFO_DATASET_B')])
        self.assertIn('dataset', sample_info_filters)
        self.assertIn('dataset', genomic_sample_filters)

    def test_one_row_per_selected_sample_and_order_is_the_querys_own(self):
        # No ORDER BY here, so insertion order decides; asserted because a client lines rows up with samples
        # by position and nothing else in this suite would catch the ordering going missing.
        self.repertoire_dataset('IGH_GEN_INFO_ROWS', samples={'S001': {}, 'S002': {}})
        result = download_rep_data.run('file', 'Human', [], [], ['IGH_GEN_INFO_ROWS'],
                                       self.selection('IGH_GEN_INFO_ROWS', 'S001', 'S002'),
                                       {'type': 'Sample info (CSV)', 'filters': []})
        names = [row['sample_name'] for row in self.csv_rows(self.artefact_path(result))]
        self.assertEqual(names, ['S001', 'S002'])

    def test_csv_uses_the_excel_dialect_so_rows_are_crlf(self):
        path, rows = self.export('IGH_GEN_INFO_CRLF')
        raw = path.read_bytes()
        # dialect='excel' terminates every written line with CRLF, header included.
        self.assertEqual(raw.count(b'\r\n'), len(rows) + 1)

    def test_attachment_name_is_the_declared_one(self):
        # The client sees this name, so it must stay the name send_report was given. Nothing is written
        # under the locus, so only the attachment name and its presence are pinned here.
        self.repertoire_dataset('IGH_GEN_INFO_ATTACH', samples={'S001': {}})
        result = download_rep_data.run('file', 'Human', [], [], ['IGH_GEN_INFO_ATTACH'],
                                       self.selection('IGH_GEN_INFO_ATTACH', 'S001'),
                                       {'type': 'Sample info (CSV)', 'filters': []})
        self.assertEqual(result['filename'], 'sample_info.csv')
        self.assertTrue(self.artefact_path(result).exists())

    # -- issue #101: the client's filters have to narrow this branch, not be ignored by it -----

    def export_filtered(self, locus, samples, selected, filters):
        """Write the 'Sample info' CSV for one dataset with an explicit selection and filter."""

        self.repertoire_dataset(locus, samples=samples)
        result = download_rep_data.run('file', 'Human', [], [], [locus], self.selection(locus, *selected),
                                       {'type': 'Sample info (CSV)', 'filters': filters})
        return self.csv_rows(self.artefact_path(result))

    def test_a_filter_narrows_the_metadata_rows(self):
        # Issue #101: this branch used to read no filter at all, so a client that narrowed its own selection
        # got every selected sample's row back while download_gen_data passes params['filters'] into
        # find_genomic_samples for this very choice. Three samples are seeded and all three ticked; the filter
        # keeps two of them, so the export must carry those two rows and no third one.
        rows = self.export_filtered('IGH_INFO_FILTERED', {'S001': {}, 'S002': {}, 'S003': {}},
                                    ('S001', 'S002', 'S003'),
                                    [{'field': 'sample_name', 'op': 'in', 'value': ['S001', 'S002']}])
        self.assertEqual([row['sample_name'] for row in rows], ['S001', 'S002'])

    def test_a_filter_narrows_within_the_selection_rather_than_replacing_it(self):
        # The filter is applied to the selection rather than to the dataset: S003 satisfies it but was never
        # ticked, and S001 was ticked but does not satisfy it. Both must stay out, or a filter would widen an
        # export past what the client selected.
        rows = self.export_filtered('IGH_INFO_INTERSECTION', {'S001': {}, 'S002': {}, 'S003': {}},
                                    ('S001', 'S002'),
                                    [{'field': 'sample_name', 'op': 'in', 'value': ['S002', 'S003']}])
        self.assertEqual([row['sample_name'] for row in rows], ['S002'])

    def test_a_filter_matching_nothing_writes_only_the_header_row(self):
        # The boundary is an empty but valid artefact rather than a crash: the header is still the declared
        # column set, so a client parsing this download sees no rows rather than a malformed file.
        rows = self.export_filtered('IGH_INFO_NO_MATCH', {'S001': {}, 'S002': {}}, ('S001', 'S002'),
                                    [{'field': 'sample_name', 'op': 'ilike', 'value': 'ZZZ%'}])
        self.assertEqual(rows, [])

    def test_a_filter_is_applied_within_each_dataset_rather_than_across_them(self):
        # The name resolution queries every dataset in one call, so grouping has to hold as well as narrowing:
        # S002 belongs to the first dataset and S003 to the second, and the filter keeps both of them while
        # dropping the sample that shares the first dataset's name space. Rows come back dataset by dataset.
        self.repertoire_dataset('IGH_INFO_MULTI_A', samples={'S001': {}, 'S002': {}})
        self.repertoire_dataset('IGH_INFO_MULTI_B', samples={'S003': {}})
        result = download_rep_data.run('file', 'Human', [], [], ['IGH_INFO_MULTI_A', 'IGH_INFO_MULTI_B'],
                                       self.selection('IGH_INFO_MULTI_A', 'S001', 'S002') +
                                       self.selection('IGH_INFO_MULTI_B', 'S003'),
                                       {'type': 'Sample info (CSV)',
                                        'filters': [{'field': 'sample_name', 'op': 'in', 'value': ['S002', 'S003']}]})
        rows = self.csv_rows(self.artefact_path(result))
        self.assertEqual([row['sample_name'] for row in rows], ['S002', 'S003'])


# ---------------------------------------------------------- repertoire sample files --------------


class RepertoireSampleFilesTests(DownloadReportFixture):
    """The 'Sample files (ZIP)' choice archives the recorded directories and plot paths."""

    def export(self, locus, columns=None, filters=None):
        """Seed the named samples with the given file columns and selection, then run the ZIP choice on them."""

        samples = columns if columns is not None else {'S001': {}}
        self.repertoire_dataset(locus, samples=samples)
        result = download_rep_data.run('file', 'Human', [], [], [locus], self.selection(locus, *samples.keys()),
                                       {'type': 'Sample files (ZIP)', 'filters': filters or []})
        return self.artefact_path(result)

    @staticmethod
    def dataset_root(locus):
        """The directory download_rep_data walks for a locus: the recorded path relative to it."""

        base = Path(backend.app.config['STATIC_PATH']) / 'study_data' / 'VDJbase' / 'samples' / SPECIES
        return base / locus

    def test_a_recorded_genotype_directory_is_archived_in_full(self):
        # The tree on disk, not the recorded value alone: a nested file is included because it exists.
        root = self.dataset_root('IGH_FILES_A')
        write_file(root / 'S001' / 'genotypes.tsv.gz', 'geno')
        write_file(root / 'S001' / 'nested' / 'rc.csv', 'rc')
        archive = self.export('IGH_FILES_A', {'S001': {'genotype': 'samples/S001/genotypes.tsv.gz'}})
        # The dataset directory is stripped from every member, so names are relative to it rather than
        # rooted: a leading separator would be an absolute path the client cannot use.
        expected_members = ['IGH_FILES_A/S001/genotypes.tsv.gz', 'IGH_FILES_A/S001/nested/rc.csv']
        self.assertEqual(self.zip_members(archive), expected_members)

    def test_archive_members_round_trip_to_the_content_written_on_disk(self):
        # Member names come from the recorded value with its prefix stripped, and contents must survive
        # compression: a member that exists but reads back empty is not an archive.
        root = self.dataset_root('IGH_FILES_B')
        write_file(root / 'S001' / 'genotypes.tsv.gz', 'geno')
        archive = self.export('IGH_FILES_B', {'S001': {'genotype': 'samples/S001/genotypes.tsv.gz'}})
        self.assertEqual(self.zip_member_content(archive, 'IGH_FILES_B/S001/genotypes.tsv.gz'), 'geno')

    def test_a_sample_with_no_genotype_file_contributes_nothing(self):
        # Nothing recorded and nothing on disk: the archive is valid but empty rather than a crash or a
        # guess at where files might be. A separate locus keeps this immune to leftover trees.
        self.assertEqual(self.zip_members(self.export('IGH_FILES_EMPTY')), [])

    def test_an_empty_recorded_path_is_skipped_rather_than_archived_as_the_root(self):
        # An empty string is as good as no value here, and the distinction matters: joining one onto the
        # walk root would archive every file under it for a sample whose files were never recorded.
        root = self.dataset_root('IGH_FILES_UNSET')
        write_file(root / 'S001' / 'genotypes.tsv.gz', 'geno')
        write_file(root / 'S002' / 'genotypes.tsv.gz', 'geno')
        samples = {'S001': {'genotype': 'samples/S001/genotypes.tsv.gz'}, 'S002': {'genotype': ''}}
        archive = self.export('IGH_FILES_UNSET', samples)
        self.assertEqual(self.zip_members(archive), ['IGH_FILES_UNSET/S001/genotypes.tsv.gz'])

    def test_directories_already_walked_are_not_walked_again(self):
        # Two samples recorded against one directory must yield one archive of it: the report guards on
        # the list of directories already added, and a second copy would double every member.
        root = self.dataset_root('IGH_FILES_C')
        write_file(root / 'S001' / 'genotypes.tsv.gz', 'geno')
        write_file(root / 'S001' / 'rc.csv', 'rc')
        samples = {'S001': {'genotype': 'samples/S001/genotypes.tsv.gz'},
                   'S002': {'genotype': 'samples/S001/genotypes.tsv.gz'}}
        archive = self.export('IGH_FILES_C', samples)
        expected_members = ['IGH_FILES_C/S001/genotypes.tsv.gz', 'IGH_FILES_C/S001/rc.csv']
        self.assertEqual(self.zip_members(archive), expected_members)

    def test_a_plot_stored_at_the_dataset_root_is_added_separately(self):
        # The plot is recorded as a dataset-relative path and archived on its own line; no genotype
        # directory is walked, because no sample points at one.
        root = self.dataset_root('IGH_FILES_D')
        write_file(root / 'plot.pdf', 'plot')
        members = self.zip_members(self.export('IGH_FILES_D', {'S001': {'igsnper_plot_path': 'plot.pdf'}}))
        self.assertEqual(members, ['IGH_FILES_D/plot.pdf'])

    def test_a_plot_inside_the_genotype_directory_is_archived_twice(self):
        # Finding 3 in the module docstring: the walk and the separate plot line both match it. Pinned at
        # reference behaviour pending issue #98, including the warning zipfile emits for a repeated name.
        root = self.dataset_root('IGH_FILES_E')
        write_file(root / 'S001' / 'genotypes.tsv.gz', 'geno')
        write_file(root / 'S001' / 'plot.pdf', 'plot')
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            archive = self.export('IGH_FILES_E', {'S001': {
                'genotype': 'samples/S001/genotypes.tsv.gz', 'igsnper_plot_path': 'S001/plot.pdf'}})
        members = self.zip_members(archive)
        self.assertEqual(members.count('IGH_FILES_E/S001/plot.pdf'), 2, members)
        # zipfile quotes the repeated member name in its warning; matching on a substring that excludes the
        # quotes would let a differently-worded warning pass.
        duplicate_warnings = [str(entry.message) for entry in caught
                              if issubclass(entry.category, UserWarning) and 'Duplicate name' in str(entry.message)]
        self.assertEqual(duplicate_warnings, ["Duplicate name: 'IGH_FILES_E/S001/plot.pdf'"])

    def test_attachment_name_is_the_declared_one(self):
        # The client sees this name, so it must stay the name send_report was given. Nothing is written
        # under the locus, so only the attachment name is pinned here.
        self.repertoire_dataset('IGH_FILES_F', samples={'S001': {}})
        result = download_rep_data.run('file', 'Human', [], [], ['IGH_FILES_F'], self.selection('IGH_FILES_F', 'S001'),
                                       {'type': 'Sample files (ZIP)', 'filters': []})
        self.assertEqual(result['filename'], 'sample_data.zip')

    # -- issue #101: the client's filters have to narrow this archive too, not be ignored by it ------

    def test_a_filter_narrows_which_samples_are_archived(self):
        root = self.dataset_root('IGH_FILES_FILTERED')
        write_file(root / 'S001' / 'genotypes.tsv.gz', 'geno')
        write_file(root / 'S002' / 'genotypes.tsv.gz', 'geno')
        write_file(root / 'S003' / 'genotypes.tsv.gz', 'geno')
        samples = {'S001': {'genotype': 'samples/S001/genotypes.tsv.gz'},
                   'S002': {'genotype': 'samples/S002/genotypes.tsv.gz'},
                   'S003': {'genotype': 'samples/S003/genotypes.tsv.gz'}}
        archive = self.export('IGH_FILES_FILTERED', samples,
                              [{'field': 'sample_name', 'op': 'in', 'value': ['S001', 'S002']}])
        expected_members = ['IGH_FILES_FILTERED/S001/genotypes.tsv.gz', 'IGH_FILES_FILTERED/S002/genotypes.tsv.gz']
        self.assertEqual(self.zip_members(archive), expected_members)

    def test_a_filter_narrows_within_the_selection_rather_than_replacing_it(self):
        # S003 satisfies the filter but was never ticked, and S001 was ticked but does not satisfy it: both stay
        # out. A filter that widened an archive past the ticked selection would hand back files no client asked
        # for, so it is applied to the selection rather than to the dataset.
        root = self.dataset_root('IGH_FILES_INTERSECTION')
        write_file(root / 'S001' / 'genotypes.tsv.gz', 'geno')
        write_file(root / 'S002' / 'genotypes.tsv.gz', 'geno')
        write_file(root / 'S003' / 'genotypes.tsv.gz', 'geno')
        samples = {'S001': {'genotype': 'samples/S001/genotypes.tsv.gz'},
                   'S002': {'genotype': 'samples/S002/genotypes.tsv.gz'}}
        archive = self.export('IGH_FILES_INTERSECTION', samples,
                              [{'field': 'sample_name', 'op': 'in', 'value': ['S002', 'S003']}])
        self.assertEqual(self.zip_members(archive), ['IGH_FILES_INTERSECTION/S002/genotypes.tsv.gz'])

    def test_a_filter_matching_nothing_writes_an_empty_archive(self):
        # The boundary is a valid but empty archive rather than a crash: the client's filters matched none of the
        # ticked samples, and an empty ZIP says so instead of falling back to everything.
        root = self.dataset_root('IGH_FILES_NO_MATCH')
        write_file(root / 'S001' / 'genotypes.tsv.gz', 'geno')
        archive = self.export('IGH_FILES_NO_MATCH', {'S001': {'genotype': 'samples/S001/genotypes.tsv.gz'}},
                              [{'field': 'sample_name', 'op': 'ilike', 'value': 'ZZZ%'}])
        self.assertEqual(self.zip_members(archive), [])


# --------------------------------------------------------- repertoire sequence export ------------


class RepertoireSequenceTests(DownloadReportFixture):
    """The two FASTA choices emit every allele the filters leave, in the order found."""

    LOCUS = 'IGH_SEQ'

    def seed(self, alleles=None):
        """One sample of a fresh repertoire dataset holding ``{allele: (gene name, sequence)}``."""

        database = self.register_repertoire_database(self.LOCUS)
        samples = seed_repertoire_samples(database, 'P_S1', {'S001': {}})
        return seed_alleles_for(database, samples['S001'], alleles or {'IGHV3-5*01': (GENE_NAME, REP_SEQ)})

    def export(self, choice, filters=None):
        """Run one FASTA choice against the dataset ``seed`` just created and read the records back."""

        result = download_rep_data.run('file', 'Human', [], [], [self.LOCUS], self.selection(self.LOCUS, 'S001'),
                                       {'type': choice, 'filters': filters or []})
        return self.fasta_records(self.artefact_path(result))

    def test_ungapped_strips_every_recorded_dot(self):
        # UNGPED_SEQ is an independent literal of the same sequence with no dots, so a report that removed
        # a dot from the wrong place would still fail here.
        self.seed()
        self.assertEqual(self.export('Ungapped sequences (FASTA)'),
                         [('IGHV3-5*01|Human|IGH_SEQ', UNGPED_SEQ)])

    def test_gapped_keeps_the_recorded_dots(self):
        self.seed()
        self.assertEqual(self.export('Gapped sequences (FASTA)'),
                         [('IGHV3-5*01|Human|IGH_SEQ', REP_SEQ)])

    def test_a_dot_free_sequence_is_identical_under_both_choices(self):
        # Both exports must produce the same record for a sequence with no gaps recorded; that is what makes
        # the two choices differ only where they should, rather than on every record.
        alleles = {'IGHV3-5*01': (GENE_NAME, PLAIN_SEQ)}
        self.seed(alleles)
        self.assertEqual(self.export('Ungapped sequences (FASTA)'), [('IGHV3-5*01|Human|IGH_SEQ', PLAIN_SEQ)])
        self.assertEqual(self.export('Gapped sequences (FASTA)'), [('IGHV3-5*01|Human|IGH_SEQ', PLAIN_SEQ)])

    def test_record_identifiers_carry_name_species_dataset(self):
        # The identifier is the report's own construction, not an IMGT convention: changing species or
        # dataset must show up in it rather than silently reusing a stale one.
        self.seed(TWO_REPERTOIRE_ALLELES)
        self.assertEqual(self.export('Ungapped sequences (FASTA)'),
                         [('IGHV3-5*01|Human|IGH_SEQ', UNGPED_SEQ), ('IGHV9-9*01|Human|IGH_SEQ', PLAIN_SEQ)])

    def test_attachment_name_carries_the_species(self):
        # The client sees this name, so it must stay the name send_report was given.
        self.seed()
        result = download_rep_data.run('file', 'Human', [], [], [self.LOCUS], self.selection(self.LOCUS, 'S001'),
                                       {'type': 'Ungapped sequences (FASTA)', 'filters': []})
        self.assertEqual(result['filename'], 'Human_sequences.fasta')

    def test_selection_of_samples_narrows_allele_rows(self):
        # Finding 4 in the module docstring, repertoire side. find_sequences groups the selection by dataset and
        # passes those names into find_vdjbase_sequences, so an allele only comes back when a ticked sample
        # carries it: ticking one of two samples shrinks the export from three records to two.
        database = self.register_repertoire_database('IGH_SCOPE')
        samples = seed_repertoire_samples(database, 'P_S1', {'S001': {}, 'S002': {}})
        seed_alleles_for(database, samples['S001'], TWO_REPERTOIRE_ALLELES)
        seed_alleles_for(database, samples['S002'], {'IGHV3-5*02': (GENE_NAME, PLAIN_SEQ)})
        single = download_rep_data.run('file', 'Human', [], [], ['IGH_SCOPE'], self.selection('IGH_SCOPE', 'S001'),
                                       {'type': 'Ungapped sequences (FASTA)', 'filters': []})
        both = download_rep_data.run('file', 'Human', [], [], ['IGH_SCOPE'], self.selection('IGH_SCOPE', 'S001', 'S002'),
                                     {'type': 'Ungapped sequences (FASTA)', 'filters': []})
        self.assertEqual(self.fasta_records(self.artefact_path(single)),
                         [('IGHV3-5*01|Human|IGH_SCOPE', UNGPED_SEQ), ('IGHV9-9*01|Human|IGH_SCOPE', PLAIN_SEQ)])
        self.assertEqual(self.fasta_records(self.artefact_path(both)),
                         [('IGHV3-5*01|Human|IGH_SCOPE', UNGPED_SEQ), ('IGHV9-9*01|Human|IGH_SCOPE', PLAIN_SEQ),
                          ('IGHV3-5*02|Human|IGH_SCOPE', PLAIN_SEQ)])

    def test_selecting_a_second_sample_narrows_to_only_its_own_allele(self):
        # The narrowing has to key on which sample was ticked rather than simply prefer the first: an export of
        # S002 alone must not carry either of S001's alleles, or a selection would narrow by position.
        database = self.register_repertoire_database('IGH_SCOPE')
        samples = seed_repertoire_samples(database, 'P_S1', {'S001': {}, 'S002': {}})
        seed_alleles_for(database, samples['S001'], TWO_REPERTOIRE_ALLELES)
        seed_alleles_for(database, samples['S002'], {'IGHV3-5*02': (GENE_NAME, PLAIN_SEQ)})
        result = download_rep_data.run('file', 'Human', [], [], ['IGH_SCOPE'], self.selection('IGH_SCOPE', 'S002'),
                                       {'type': 'Ungapped sequences (FASTA)', 'filters': []})
        self.assertEqual(self.fasta_records(self.artefact_path(result)),
                         [('IGHV3-5*02|Human|IGH_SCOPE', PLAIN_SEQ)])

    def test_a_selection_of_unlinked_samples_exports_no_records(self):
        # A ticked sample that carries no allele narrows the export to nothing rather than falling back on the
        # whole dataset: an empty but valid artefact is what a client must be able to parse.
        database = self.register_repertoire_database('IGH_SCOPE')
        samples = seed_repertoire_samples(database, 'P_S1', {'S001': {}})
        seed_alleles_for(database, samples['S001'], TWO_REPERTOIRE_ALLELES)
        result = download_rep_data.run('file', 'Human', [], [], ['IGH_SCOPE'], self.selection('IGH_SCOPE', 'G999'),
                                       {'type': 'Ungapped sequences (FASTA)', 'filters': []})
        self.assertEqual(self.fasta_records(self.artefact_path(result)), [])

    def test_filters_restrict_which_sequences_are_exported(self):
        # A filter must actually narrow the export, or every case that passes one would pass without it.
        self.seed(TWO_REPERTOIRE_ALLELES)
        records = self.export('Ungapped sequences (FASTA)', filters=[{'field': 'gene_name', 'op': '==',
                                                                     'value': OTHER_GENE_NAME}])
        self.assertEqual(records, [('IGHV9-9*01|Human|IGH_SEQ', PLAIN_SEQ)])

    def test_a_filter_matching_nothing_exports_no_records(self):
        # The boundary is an empty but valid artefact rather than a crash: the report writes what SeqIO has.
        self.seed()
        records = self.export('Ungapped sequences (FASTA)', filters=[{'field': 'name', 'op': 'ilike',
                                                                     'value': 'ZZZ%'}])
        self.assertEqual(records, [])


# -------------------------------------------------------------------- genomic dispatch ------------


class GenomicDispatchTests(DownloadReportFixture):
    """Every choice the registry declares for download_gen_data produces a real artefact."""

    def seed_dataset(self, locus='IGH'):
        database = self.register_genomic_database(locus)
        samples = seed_genomic_samples(database, 'P_G1', {'G001': {'annotation_path': ANNOTATION_FILE}})
        self.genomic_alleles(database, 'G001', {'IGHV3-5*01': (GENE_NAME, GENOMIC_SEQ, GENOMIC_GAPPED_SEQ)})
        return samples

    def export_choice(self, choice):
        """Run one declared choice against a fully populated genomic dataset."""

        self.seed_dataset()
        return download_gen_data.run('file', 'Human', ['IGH'], self.selection('IGH', 'G001'), [], [],
                                     {'type': choice, 'filters': []})

    def test_every_declared_choice_produces_an_artefact(self):
        for choice in DECLARED_CHOICES:
            with self.subTest(choice=choice):
                result = self.export_choice(choice)
                self.assertEqual(result['status'], 'ok')
                self.assertTrue(self.artefact_path(result).exists())

    def test_the_artefact_extension_matches_the_declared_choice(self):
        for choice in DECLARED_CHOICES:
            with self.subTest(choice=choice):
                path = self.artefact_path(self.export_choice(choice))
                self.assertEqual(path.suffix, ARTEFACT_SUFFIXES[choice], choice)

    def test_an_unsupported_choice_is_rejected_before_anything_is_written(self):
        self.genomic_dataset('IGH_UNSUPPORTED', samples={'G001': {'annotation_path': ANNOTATION_FILE}})
        before = set(os.listdir(backend.app.config['OUTPUT_PATH']))
        with self.assertRaises(BadRequest) as ctx:
            download_gen_data.run('file', 'Human', ['IGH_UNSUPPORTED'], [{'sample_name': 'G001'}], [], [],
                                  {'type': 'Something else entirely', 'filters': []})
        self.assertEqual(ctx.exception.description, 'No output from report')
        self.assertEqual(set(os.listdir(backend.app.config['OUTPUT_PATH'])), before)

    def test_no_samples_selected_is_rejected(self):
        self.genomic_dataset('IGH_NO_SAMPLES', samples={'G001': {'annotation_path': ANNOTATION_FILE}})
        with self.assertRaises(BadRequest) as ctx:
            download_gen_data.run('file', 'Human', ['IGH_NO_SAMPLES'], [], [], [],
                                  {'type': 'Sample info (CSV)', 'filters': []})
        self.assertEqual(ctx.exception.description, 'No genomic samples were selected.')


# -------------------------------------------------------- genomic sample metadata ----------------


class GenomicSampleInfoTests(DownloadReportFixture):
    """The 'Sample info (CSV)' choice writes every declared column it can reach."""

    def export(self, locus='IGH_GEN_INFO', columns=None, subject='P_G1'):
        self.genomic_dataset(locus, subject=subject,
                             samples=columns or {'G001': {'annotation_path': ANNOTATION_FILE}})
        result = download_gen_data.run('file', 'Human', [locus], [{'sample_name': 'G001'}], [], [],
                                       {'type': 'Sample info (CSV)', 'filters': []})
        path = self.artefact_path(result)
        return path, self.csv_rows(path)

    def test_header_row_is_the_declared_column_set(self):
        path, rows = self.export('IGH_GEN_INFO_HEADER')
        header_row = list(rows[0].keys())
        # Both reports' headers are asserted against the same filter dictionary they read, so this fails when
        # a declared column is added or dropped. Unlike the repertoire side, these headers are the dictionary's
        # keys rather than its model-gated entries — one entry ('dataset') has no model because
        # find_genomic_samples sets that column itself — so a column losing its 'model' gate would shrink
        # neither side here and the report would simply stop querying it. The literal count is pinned so a key
        # appearing or vanishing on its own still fails.
        self.assertEqual(header_row, list(genomic_sample_filters.keys()))
        self.assertEqual(len(header_row), 130)

    def test_only_the_wired_metadata_columns_are_populated(self):
        locus = 'IGH_GEN_INFO_WIRED'
        path, rows = self.export(locus)
        populated = {key: value for key, value in rows[0].items() if value not in ('', None)}
        # The annotation path is rewritten to an absolute STATIC_LINK URL; the link itself is config, so it
        # is asserted through that config value rather than hardcoded into this file.
        expected_annotation = posixpath.join(backend.app.config['STATIC_LINK'], *genomic_sample_tree(locus),
                                             ANNOTATION_FILE)
        self.assertEqual(populated, {'sample_name': 'G001', 'annotation_path': expected_annotation,
                                     'patient_name': 'P_G1', 'study_name': 'DIGBY_STUDY',
                                     'dataset': locus})

    def test_local_annotation_and_contig_paths_use_url_separators(self):
        locus = 'IGH_GEN_MIXED_PATHS'
        paths = {'annotation_path': r'samples_G001\annotation/mixed.csv',
                 'contig_bam_path': r'contigs/G001\assembly.bam'}
        path, rows = self.export(locus, {'G001': paths})
        url_root = posixpath.join(backend.app.config['STATIC_LINK'], *genomic_sample_tree(locus))
        self.assertEqual(rows[0]['annotation_path'], f'{url_root}/samples_G001/annotation/mixed.csv')
        self.assertEqual(rows[0]['contig_bam_path'], f'{url_root}/contigs/G001/assembly.bam')

    def test_recorded_absolute_http_paths_are_left_as_they_are(self):
        annotation_url = f'http://example.com/{Path(ANNOTATION_FILE).name}'
        contig_url = 'https://example.com/contigs/G001/assembly.bam'
        path, rows = self.export('IGH_GEN_HTTP', {'G001': {'annotation_path': annotation_url,
                                                           'contig_bam_path': contig_url}})
        self.assertEqual(rows[0]['annotation_path'], annotation_url)
        self.assertEqual(rows[0]['contig_bam_path'], contig_url)

    def test_a_missing_annotation_path_is_exported_as_an_empty_cell(self):
        # find_genomic_samples logs the missing value and blanks it; the CSV must not carry 'None' or an
        # empty path fragment into a client's download.
        path, rows = self.export('IGH_GEN_NULL', {'G001': {}})
        populated = {key: value for key, value in rows[0].items() if value not in ('', None)}
        self.assertEqual(populated, {'sample_name': 'G001', 'patient_name': 'P_G1',
                                     'study_name': 'DIGBY_STUDY', 'dataset': 'IGH_GEN_NULL'})
        self.assertEqual(rows[0]['annotation_path'], '')
        self.assertEqual(rows[0]['contig_bam_path'], '')

    def test_dataset_is_a_declared_column_on_the_genomic_side(self):
        # The counterpart to the repertoire pin in RepertoireSampleInfoTests, so the asymmetry is visible
        # from one file rather than only discoverable by reading two reports.
        path, rows = self.export('IGH_GEN_DATASET')
        self.assertIn('dataset', list(rows[0].keys()))


# ---------------------------------------------------------- genomic sample files ----------------


class GenomicSampleFilesTests(DownloadReportFixture):
    """The 'Sample files (ZIP)' choice archives the reference tree and recorded annotation files."""

    def export(self, locus='IGH_GEN_FILES', reference=True):
        # The recorded value names the file actually written below, so these cases exercise a recorded
        # annotation path resolving to a real archive member rather than a bare directory walk.
        self.genomic_dataset(locus, samples={'G001': {'annotation_path': ANNOTATION_FILE}})
        if reference:
            self.seed_reference_files(locus)
        result = download_gen_data.run('file', 'Human', [locus], [{'sample_name': 'G001'}], [], [],
                                       {'type': 'Sample files (ZIP)', 'filters': []})
        return self.artefact_path(result)

    def test_reference_files_are_archived_with_no_leading_separator(self):
        # The globs are absolute; the members are what a client will see, so they must not start with '/'.
        members = self.zip_members(self.export('IGH_GEN_FILES_REF'))
        prefix = '/'.join(genomic_sample_tree('IGH_GEN_FILES_REF')) + '/'
        self.assertEqual(members, [f'{prefix}{SPECIES}_ref.fasta', f'{prefix}{SPECIES}_ref.gff3'])

    def test_a_recorded_annotation_file_is_archived_under_the_reference_tree(self):
        # The sample annotation file is reached through the rewritten path rather than by globbing, so its
        # member name must match what the rewrite produced.
        base = self.seed_reference_files('IGH_GEN_FILES_ANN')
        write_file(base / ANNOTATION_FILE, 'anno')
        members = self.zip_members(self.export('IGH_GEN_FILES_ANN'))
        annotation_member = '/'.join(genomic_sample_tree('IGH_GEN_FILES_ANN')) + f'/{ANNOTATION_FILE}'
        self.assertIn(annotation_member, members)

    def test_a_recorded_annotation_file_round_trips_to_its_content(self):
        base = self.seed_reference_files('IGH_GEN_ROUND')
        write_file(base / ANNOTATION_FILE, 'anno')
        path = self.export('IGH_GEN_ROUND')
        member = '/'.join(genomic_sample_tree('IGH_GEN_ROUND')) + f'/{ANNOTATION_FILE}'
        self.assertEqual(self.zip_member_content(path, member), 'anno')

    def test_an_empty_static_tree_produces_an_empty_but_valid_archive(self):
        # Nothing on disk to glob and nothing recorded: the archive is valid (just its end-of-archive
        # record) rather than a crash or an invented listing, and must parse.
        path = self.export('IGH_GEN_EMPTY_FILES', reference=False)
        self.assertEqual(self.zip_members(path), [])
        with zipfile.ZipFile(str(path)) as fo:
            self.assertIsNone(fo.testzip())

    def test_attachment_name_is_the_declared_one(self):
        # The branch needs a selected sample to be reached at all, and the attachment name is part of the
        # public contract. send_report is handed 'sample_data.zip' here, which is what a client will see;
        # nothing is written under this locus, so only the name is pinned.
        self.genomic_dataset('IGH_GEN_ATTACH', samples={'G001': {'annotation_path': ANNOTATION_FILE}})
        result = download_gen_data.run('file', 'Human', ['IGH_GEN_ATTACH'], [{'sample_name': 'G001'}], [], [],
                                       {'type': 'Sample files (ZIP)', 'filters': []})
        self.assertEqual(result['filename'], 'sample_data.zip')

    def test_a_selection_with_no_annotation_paths_still_exports_the_reference_tree(self):
        # Issue #97: find_genomic_samples logs 'No annotation path for sample %s' when a row's path is None,
        # and that log line indexes sample_id. The ZIP query must select it alongside annotation_path or the
        # export dies with KeyError('sample_id') before the sample files are archived. An unannotated selection
        # contributes no member of its own; the reference tree still does.
        self.seed_reference_files('IGH_GEN_NO_ANNOTATION')
        self.genomic_dataset('IGH_GEN_NO_ANNOTATION',
                             samples={'G001': {'sample_id': 'G001', 'annotation_path': None}})
        result = download_gen_data.run('file', 'Human', ['IGH_GEN_NO_ANNOTATION'], [{'sample_name': 'G001'}], [], [],
                                       {'type': 'Sample files (ZIP)', 'filters': []})
        path = self.artefact_path(result)
        prefix = '/'.join(genomic_sample_tree('IGH_GEN_NO_ANNOTATION')) + '/'
        self.assertEqual(self.zip_members(path), [f'{prefix}{SPECIES}_ref.fasta', f'{prefix}{SPECIES}_ref.gff3'])
        with zipfile.ZipFile(str(path)) as fo:
            self.assertIsNone(fo.testzip())

    def test_a_mixed_selection_archives_only_the_annotated_sample(self):
        # The unannotated row is the one that used to crash; it must contribute no member while its annotated
        # neighbour still does, so a fix cannot pass by dropping whole rows.
        base = self.seed_reference_files('IGH_GEN_MIXED')
        write_file(base / ANNOTATION_FILE, 'anno')
        samples = {'G001': {'sample_id': 'G001', 'annotation_path': ANNOTATION_FILE},
                   'G002': {'sample_id': 'G002', 'annotation_path': None}}
        self.genomic_dataset('IGH_GEN_MIXED', samples=samples)
        selected = [{'sample_name': 'G001'}, {'sample_name': 'G002'}]
        result = download_gen_data.run('file', 'Human', ['IGH_GEN_MIXED'], selected, [], [],
                                       {'type': 'Sample files (ZIP)', 'filters': []})
        prefix = '/'.join(genomic_sample_tree('IGH_GEN_MIXED')) + '/'
        self.assertEqual(self.zip_members(self.artefact_path(result)),
                         [f'{prefix}{SPECIES}_ref.fasta', f'{prefix}{SPECIES}_ref.gff3',
                          f'{prefix}{ANNOTATION_FILE}'])


# --------------------------------------------------------- genomic sequence export --------------


class GenomicSequenceTests(DownloadReportFixture):
    """The two FASTA choices read different columns of the same reference rows."""

    LOCUS = 'IGH_GEN_SEQ'
    SAMPLE = 'G001'

    def seed(self, alleles=None):
        """One sample of a fresh genomic dataset holding ``{allele: (gene name, ungapped, gapped)}``."""

        database = self.register_genomic_database(self.LOCUS)
        samples = seed_genomic_samples(database, 'P_G1', {self.SAMPLE: {'annotation_path': ANNOTATION_FILE}})
        return seed_alleles_for_genomic(database, samples[self.SAMPLE],
                                        alleles or {'IGHV3-5*01': (GENE_NAME, GENOMIC_SEQ, GENOMIC_GAPPED_SEQ)})

    def export(self, choice, filters=None, sample_names=(SAMPLE,)):
        """Run one FASTA choice against the dataset ``seed`` just created and read the records back.

        ``sample_names`` is which ticked samples reach the query; seeding still decides the rows that exist.
        """

        params = {'type': choice, 'filters': filters or []}
        result = download_gen_data.run('file', SPECIES, [self.LOCUS], self.selection(self.LOCUS, *sample_names), [],
                                       [], params)
        return self.fasta_records(self.artefact_path(result))

    def test_ungapped_reads_the_sequence_column(self):
        # The two columns differ deliberately, so a report reading the wrong one cannot pass either case.
        self.seed()
        self.assertEqual(self.export('Ungapped sequences (FASTA)'),
                         [('IGHV3-5*01|Human|IGH_GEN_SEQ', GENOMIC_SEQ)])

    def test_gapped_reads_the_gapped_sequence_column(self):
        self.seed()
        self.assertEqual(self.export('Gapped sequences (FASTA)'),
                         [('IGHV3-5*01|Human|IGH_GEN_SEQ', GENOMIC_GAPPED_SEQ)])

    def test_record_identifiers_carry_name_species_dataset(self):
        self.seed(TWO_GENOMIC_ALLELES)
        self.assertEqual(self.export('Ungapped sequences (FASTA)'),
                         [('IGHV3-5*01|Human|IGH_GEN_SEQ', GENOMIC_SEQ),
                          ('IGHV9-9*01|Human|IGH_GEN_SEQ', PLAIN_SEQ)])

    def test_attachment_name_carries_the_species(self):
        self.seed()
        result = download_gen_data.run('file', 'Human', [self.LOCUS], self.selection(self.LOCUS, self.SAMPLE), [],
                                       [], {'type': 'Ungapped sequences (FASTA)', 'filters': []})
        self.assertEqual(result['filename'], 'Human_sequences.fasta')

    def test_selection_of_samples_narrows_sequence_rows(self):
        # Finding 4 in the module docstring, genomic side. download_gen_data groups the selection by dataset and
        # passes those names into find_genomic_sequences, which restricts the query to sequences linked through
        # SampleSequence: ticking one of two samples shrinks the export from three records to two.
        database = self.register_genomic_database(self.LOCUS)
        samples = seed_genomic_samples(database, 'P_G1', {'G001': {'annotation_path': ANNOTATION_FILE},
                                                          'G002': {'annotation_path': ANNOTATION_FILE}})
        seed_alleles_for_genomic(database, samples['G001'], TWO_GENOMIC_ALLELES)
        seed_alleles_for_genomic(database, samples['G002'], {'IGHV9-9*02': (OTHER_GENE_NAME, PLAIN_SEQ, 'C.CCCC.CCCCCC')})
        self.assertEqual(self.export('Ungapped sequences (FASTA)', sample_names=[self.SAMPLE]),
                         [('IGHV3-5*01|Human|IGH_GEN_SEQ', GENOMIC_SEQ), ('IGHV9-9*01|Human|IGH_GEN_SEQ', PLAIN_SEQ)])
        self.assertEqual(self.export('Ungapped sequences (FASTA)', sample_names=[self.SAMPLE, 'G002']),
                         [('IGHV3-5*01|Human|IGH_GEN_SEQ', GENOMIC_SEQ), ('IGHV9-9*01|Human|IGH_GEN_SEQ', PLAIN_SEQ),
                          ('IGHV9-9*02|Human|IGH_GEN_SEQ', PLAIN_SEQ)])

    def test_a_selection_of_unlinked_samples_exports_no_records(self):
        # The genomic counterpart of the repertoire boundary case: a ticked sample no sequence is linked to
        # narrows the export to nothing rather than falling back on every reference row in the dataset.
        self.seed()
        self.assertEqual(self.export('Ungapped sequences (FASTA)', sample_names=['G999']), [])

    def test_a_selection_missing_its_dataset_is_refused(self):
        # Sequences are queried per dataset, so a selection that never says which dataset it came from cannot be
        # attributed to one. It is refused rather than silently narrowing to nothing, because an empty export is
        # a valid artefact and would look like a client's filter having matched nothing.
        self.seed()
        with self.assertRaises(BadRequest) as ctx:
            download_gen_data.run('file', SPECIES, [self.LOCUS], [{'sample_name': self.SAMPLE}], [], [],
                                  {'type': 'Ungapped sequences (FASTA)', 'filters': []})
        self.assertEqual(ctx.exception.description, 'Selected genomic sample G001 has no dataset')

    def test_a_row_whose_selected_column_is_empty_is_skipped(self):
        # An empty ungapped cell is skipped rather than written as an empty sequence; the export is then a
        # valid but empty FASTA, which is what a client must be able to parse.
        self.seed({'IGHV3-5*01': (GENE_NAME, '', GENOMIC_GAPPED_SEQ)})
        self.assertEqual(self.export('Ungapped sequences (FASTA)'), [])

    def test_a_filter_restricts_which_sequences_are_exported(self):
        self.seed(TWO_GENOMIC_ALLELES)
        gene_filter = {'field': 'gene_name', 'op': '==', 'value': OTHER_GENE_NAME}
        records = self.export('Ungapped sequences (FASTA)', filters=[gene_filter])
        self.assertEqual(records, [('IGHV9-9*01|Human|IGH_GEN_SEQ', PLAIN_SEQ)])

    def test_a_filter_matching_nothing_exports_no_records(self):
        self.seed()
        name_filter = {'field': 'name', 'op': 'ilike', 'value': 'ZZZ%'}
        records = self.export('Ungapped sequences (FASTA)', filters=[name_filter])
        self.assertEqual(records, [])


# ------------------------------------------------------------- download output -------------------


class DownloadOutputTests(DownloadReportFixture):
    """send_report's contract and the artefacts it points at, across both reports."""

    def test_send_report_result_is_the_public_download_contract(self):
        # The client gets status/filename/url; url is OUTPUT_REPORT_LINK plus the written file's name.
        self.repertoire_dataset('IGH_OUTPUT', samples={'S001': {}})
        result = download_rep_data.run('file', 'Human', [], [], ['IGH_OUTPUT'], self.selection('IGH_OUTPUT', 'S001'),
                                       {'type': 'Sample info (CSV)', 'filters': []})
        path = self.artefact_path(result)
        self.assertEqual(set(result.keys()), {'status', 'filename', 'url'})
        self.assertEqual(result['status'], 'ok')
        self.assertTrue(path.exists())
        self.assertEqual(result['url'], backend.app.config['OUTPUT_REPORT_LINK'] + os.path.basename(str(path)))

    def test_each_run_writes_to_its_own_artefact_while_both_exist(self):
        # make_output_file must not hand back the same name twice, or a second run would clobber the first
        # client's download. Two runs of one report are the cheapest way to prove it.
        self.repertoire_dataset('IGH_UNIQUE', samples={'S001': {}})
        first = download_rep_data.run('file', 'Human', [], [], ['IGH_UNIQUE'], self.selection('IGH_UNIQUE', 'S001'),
                                      {'type': 'Sample info (CSV)', 'filters': []})
        second = download_rep_data.run('file', 'Human', [], [], ['IGH_UNIQUE'], self.selection('IGH_UNIQUE', 'S001'),
                                       {'type': 'Sample info (CSV)', 'filters': []})
        self.assertNotEqual(self.artefact_path(first), self.artefact_path(second))
        self.assertTrue(self.artefact_path(first).exists())
        self.assertTrue(self.artefact_path(second).exists())

    def test_the_artefact_lands_under_output_path_with_a_matching_extension(self):
        # A report writes only through make_output_file, so its artefact cannot appear anywhere else in the
        # app's tree; asserting on that file's own name rather than the whole directory keeps this from
        # turning into an assertion about other suites' leftovers.
        self.genomic_dataset('IGH_OUTFILE', samples={'G001': {'annotation_path': ANNOTATION_FILE}})
        result = download_gen_data.run('file', 'Human', ['IGH_OUTFILE'], [{'sample_name': 'G001'}], [], [],
                                       {'type': 'Sample info (CSV)', 'filters': []})
        path = self.artefact_path(result)
        self.assertEqual(path.parent, Path(backend.app.config['OUTPUT_PATH']))
        self.assertEqual(path.suffix, '.csv')

    def test_two_loci_do_not_share_static_files(self):
        # The shared STATIC_PATH dependency stated in the module docstring, asserted rather than assumed: a
        # run archives its own locus's tree and nothing else. Unregistered loci fail before any glob runs,
        # which is the other half of the statement — the archive that comes back belongs to the first locus
        # alone, and the second never gets one at all.
        base = self.seed_reference_files('IGH_LOCUS_ONE')
        write_file(base / ANNOTATION_FILE, 'anno')
        self.genomic_dataset('IGH_LOCUS_ONE', samples={'G001': {'annotation_path': ANNOTATION_FILE}})
        first = download_gen_data.run('file', 'Human', ['IGH_LOCUS_ONE'], [{'sample_name': 'G001'}], [], [],
                                      {'type': 'Sample files (ZIP)', 'filters': []})
        with self.assertRaises(BadRequest):
            download_gen_data.run('file', 'Human', ['IGH_LOCUS_TWO'], [], [], [],
                                  {'type': 'Sample files (ZIP)', 'filters': []})
        members = self.zip_members(self.artefact_path(first))
        prefix = '/'.join(genomic_sample_tree('IGH_LOCUS_ONE')) + '/'
        self.assertEqual(members, [f'{prefix}{SPECIES}_ref.fasta', f'{prefix}{SPECIES}_ref.gff3',
                                   f'{prefix}{ANNOTATION_FILE}'])


if __name__ == '__main__':
    unittest.main()
