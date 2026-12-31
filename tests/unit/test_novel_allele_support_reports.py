"""Registered novel-allele support reports: registry, selection and parsing contract.

Issue #39 — "Verify registered novel-allele support reports". The two reports under test are both
listed in ``api/reports/reports.json`` (the catalogue that decides scope, see tests/unit/test_report_scope.py):

* ``novel_samples`` — itemises the samples that support each AIRR-seq novel inference, with the
  associated read counts from ``AllelesSample`` (attachment ``{species}_novels_in_samples.csv``).
* ``novel_haplotypes`` — itemises per novel inference the haplotype-evidence records that support
  it, carrying the raw ``HaplotypeEvidence.counts`` string through verbatim plus parsed
  ``novel_count``/``total_count`` (attachment ``{species}_haplotypes_in_samples.csv``).

Both entries declare ``format: ["xls"]``, ``scope: ["rep_sample"]``, ``filter_params: true`` and the
thumbnail ``allele_support.png``, and both advertise the same four parameters — ``ambiguous_alleles``,
``sort_order``, ``f_kdiff`` and ``read_length``. The registry is resolved live in this module, so a
catalogue edit cannot drift past the suite silently. Unregistered legacy report implementations stay
out of scope per tests/README.md, and neither module is expanded or edited here: verification only.

Both reports are exercised through run() with the dispatcher's signature (format, species,
genomic_datasets, genomic_samples, rep_datasets, rep_samples, params) against in-memory SQLite
databases seeded through the real models — real joins, real filtering, no mocked computation output.
As usual for these tests, ``load_app()`` runs before the report modules are imported so they bind the
patched configuration, and ``apply_rep_filter_params`` receives the three ``f_*`` keys it requires.

Hand-derived dataset (species 'Human'), scenarios that repeat it:

    Genes      IGHV3-20  type V            locus_order/alpha_order unset (never consumed here)
               IGHJ4     type J
               IGHD5-18  type D, pseudo_gene=True
    Samples    S1 -> protocol 'full'      S2 -> protocol 'short'
    Alleles and measurements (count / total_count on AllelesSample):

        allele                gene       sample  novel   count/total
        IGHV3-20*NOV1         IGHV3-20   S1      True    5 / 9
        IGHV3-20*01           IGHV3-20   S1      False   7 / 21   (control, must not appear)
        IGHD5-18*PSE          IGHD5-18   S1      True    1 / 4    (pseudo-gene; excluded unless asked)
        IGHJ4*NOV2            IGHJ4      S2      True    3 / 6

    Default run (both read lengths, no gene filters): exactly the two novel rows for S1 and S2 —
    every advertised filter is a no-op here except f_pseudo_genes (falsy => pseudo_gene == 0 drops
    IGHD5-18*PSE) and the sample/gene membership IN lists. Under read_length 'Only include inferences
    from full-length reads' only S1's inference survives, because S2 is short-read.

Hand-derived haplotype-evidence parsing (novel_haplotypes). ``HaplotypeEvidence.counts`` strings are
built by db/vdjbase_confidence.py::gather_haplo_data as ', '.join('%s (%s)'), so an element naming
an allele carries a single space before its opening paren. The report splits the string on '),',
takes the parenthesised part of each element stripped of parens and spaces, treats comma-separated
integers inside as one value with max(), and attributes novel_count only when the uppercase allele
suffix of the novel name plus a literal space (e.g. 'NOV1 ' for a novel named 'IGHV3-20*NOV1')
appears inside an element. The suffix test is case-sensitive: counts that spell the same allele in
lowercase never fire, so an evidence record can enumerate the novel and still yield zero attribution.

    counts string                                          novel / total   why
    -----------------------------------------------------  --------------  -------------------------
    'IGHV3-20*NOV1 (4), IGHK*02 (2)'                      4 / 6           canonical gather_haplo_data
                                                                           form; the space before the paren fires attribution
    'IGHV3-20*NOV1(7), IGHD5-18*Del (1)'                  0 / 8           no space after the token, so nothing is
                                                                           attributed even though the allele is named; totals
                                                                           still sum every element's max
    'IGHV3-20*NOV1  (4,5), IGHK*02 (2)'                    5 / 7           max(4, 5) = 5 is the element's value, and the
                                                                           totals use that same max
    'IGHV3-20*NOV1  (3,8,10)'                             10 / 10          one element; attribution plus three-value max
    'IGHV3-20*NOV1'                                       0 / 0           split('(')[1] raises IndexError before any
                                                                           accumulation; handler zeroes novel_count
    'IGHV3-20*NOV1 (x)'                                   0 / 0           int('x') raises ValueError on the first element
    'IGHV3-20*NOV1 (4), BAD'                              0 / 4           first element accumulates total 4 and attributes
                                                                           novel 4; second raises IndexError, and the handler
                                                                           zeroes novel_count but NOT total_count — partial
                                                                           totals survive. Each malformed string additionally
                                                                           prints 'Error in parsing haplotype counts: <string>'
                                                                           to stdout before zeroing.
    'IGHV3-20*nov1 (4), IGHK*02 (2)'                      0 / 6           the same allele spelled lowercase in the counts;
                                                                           the suffix match is case-sensitive, so nothing is
                                                                           attributed even though the element names it.

Floating-point policy: neither report performs float arithmetic on anything it emits. Counts are
written from Integer columns as plain integers, and the parsed counters are ints; classifications
are exact string matches ('Only' substring test, IN lists). Every assertion below therefore compares
exactly, with no approved tolerance anywhere — recorded here so that if a future change introduces
float output this statement has to be revisited alongside it.

Ordering caveats: within a dataset the report issues plain queries with no ORDER BY, and neither
report sorts its own result rows (sort_order reaches gene ordering inside apply_rep_filter_params,
whose list is then discarded as an IN list). Content tests therefore compare sorted projections —
SQLite's insertion-order output is not a contract. The one ordering that IS observable is the dataset
blocks: rep_samples grouped by dataset are iterated in first-appearance order, so a multi-dataset run
emits blocks in selection order; that is asserted directly where exactly one novel per dataset makes
row positions deterministic.

Advertised-but-unread parameters: both modules read only ``read_length`` from params. ``ambiguous_alleles``,
``sort_order`` and ``f_kdiff`` are declared by the catalogue but never consumed, so DocumentedNoOpParametersTests
pins that as current behaviour — reference behaviour, not approved behaviour; what they *should* do is
deferred to the follow-up issue referenced in #39's close comment. The registry also declares format 'xls'
while both modules write CSV artefacts under a '.csv' attachment name; ArtefactContractTests pins that
mismatch as the current contract rather than resolving it silently inside this ticket.
"""

import contextlib
import importlib
import inspect
import io
import json
import os
import unittest
from pathlib import Path

import pandas as pd
from sqlalchemy import create_engine
from sqlalchemy.orm import sessionmaker
from werkzeug.exceptions import BadRequest

ROOT = Path(__file__).resolve().parents[2]

from tests.support import load_app  # noqa: E402

backend = load_app()

from api.reports import novel_haplotypes, novel_samples  # noqa: E402
from db.vdjbase_airr_model import DataPro, Patient, Sample, SeqProtocol, Study, TissuePro  # noqa: E402
from db.vdjbase_model import Allele, AllelesSample, Base, Gene, HaplotypeEvidence  # noqa: E402

SPECIES = 'Human'

READ_LENGTH_OPTIONS = [
    'Only include inferences from full-length reads',
    'Include inferences from full-length and short reads',
]

ONLY_READ_LENGTHS = READ_LENGTH_OPTIONS[0]
BOTH_READ_LENGTHS = READ_LENGTH_OPTIONS[1]

CSV_HEADER_NOVEL_SAMPLES = ['name', 'sample', 'novel_count', 'total_count']
CSV_HEADER_NOVEL_HAPLOTYPES = ['name', 'sample', 'hap_gene', 'counts', 'novel_count', 'total_count']

NOVEL_SAMPLES_ATTACHMENT = '%s_novels_in_samples.csv' % SPECIES
NOVEL_HAPLOTYPES_ATTACHMENT = '%s_haplotypes_in_samples.csv' % SPECIES

# The two registered reports as one table: the module to run, the header line its CSV carries and
# the attachment name send_report advertises. Scenarios that need both reports at once iterate this
# so an edit to either catalogue entry surfaces in every scenario instead of half of them.
REPORT_CASES = (
    (novel_samples, CSV_HEADER_NOVEL_SAMPLES, NOVEL_SAMPLES_ATTACHMENT),
    (novel_haplotypes, CSV_HEADER_NOVEL_HAPLOTYPES, NOVEL_HAPLOTYPES_ATTACHMENT),
)


def sample_dict(name='S1', dataset='IGH'):
    """A repertoire sample dict exactly as the report runner receives one."""

    return {'sample_name': name, 'dataset': dataset}


class InMemoryDatabase:
    """Stand-in for the deployed content provider that run() consumes.

    One engine per instance owns a private in-memory SQLite database built from the shared model
    metadata; get_session() hands out sessions bound to it, matching the ContentProvider contract.
    Rows are seeded through one long-lived session so committed objects stay readable afterwards.
    """

    def __init__(self, base):
        self.engine = create_engine('sqlite://')
        base.metadata.create_all(self.engine)
        self._session_factory = sessionmaker(bind=self.engine)
        self._seed_session = self._session_factory()

    def get_session(self):
        return self._session_factory()

    def seed(self, obj):
        """Commit one object into the private database and return it."""

        self._seed_session.add(obj)
        self._seed_session.commit()
        return obj

    def close(self):
        """Release the provider at the end of a case: seeding session first, then the engine."""

        self._seed_session.close()
        self.engine.dispose()


class RepertoireDatabase(InMemoryDatabase):
    """A repertoire dataset provider; samples wire only to the join rows Sample requires."""

    def __init__(self):
        super().__init__(Base)
        # Sample.patient_id/study_id/seq_protocol_id/tissue_pro_id/data_pro_id are non-nullable, so
        # every seeded sample can only hang off rows that already exist: seed_support_subject()
        # creates one shared Study/Patient per invocation (see that helper), and the three join rows
        # below serve every assignment in this database. The protocol row here is the
        # complete_sequences-NULL default; assignments with an explicit read length get their own
        # protocol row there instead.
        self._join_ids = {row.__table__.name: row.id for row in
                          (self.seed(SeqProtocol()), self.seed(TissuePro()), self.seed(DataPro()))}

    def join_ids(self):
        return dict(self._join_ids)


def seed_support_subject(db, assignments):
    """Wire study/patient/sample rows; returns {sample_name: Sample}.

    Each assignment is (sample_name, read_length_protocol). The protocol string becomes the sample's
    SeqProtocol.complete_sequences value, which is the column the read-length filter reads; None falls
    back to the provider's shared NULL-protocol row. Call once per dataset — a second call would seed
    duplicate study/patient rows, so extra samples for a dataset belong in the same call.
    """

    join_ids = db.join_ids()
    study_row = db.seed(Study(study_name='DIGBY_STUDY'))
    # One shared Study/Patient row per invocation; every assignment in the call hangs off it. The
    # patient name is only a unique label — no report path here reads that column back.
    patient_row = db.seed(Patient(patient_name=assignments[0][0], study_id=study_row.id))
    samples = {}
    for name, read_length_protocol in assignments:
        protocol_id = join_ids['seq_protocol']
        if read_length_protocol is not None:
            protocol_id = db.seed(SeqProtocol(complete_sequences=read_length_protocol)).id
        samples[name] = db.seed(Sample(sample_name=name, study_id=study_row.id, patient_id=patient_row.id,
                                       seq_protocol_id=protocol_id, tissue_pro_id=join_ids['tissue_pro'],
                                       data_pro_id=join_ids['data_pro']))
    return samples


def make_gene(db, name, gene_type='V', pseudo_gene=False):
    """A repertoire Gene row; pseudo_gene is seeded explicitly because apply_rep_filter_params filters
    on 'pseudo_gene == 0' whenever f_pseudo_genes is falsy, and a NULL column would silently drop the gene."""

    return db.seed(Gene(name=name, type=gene_type, family='IGHV', species='Homo sapiens',
                        pseudo_gene=pseudo_gene))


def make_allele(db, gene_row, name, novel=False):
    """A repertoire Allele row for a novel-support report; seq and friends are never read here."""

    return db.seed(Allele(name=name, gene_id=gene_row.id, seq='', seq_len='0', appears=1,
                          novel=novel, is_single_allele=True, pipeline_name='', similar='',
                          low_confidence=False, max_kdiff=0))


def add_allele_sample(db, allele_row, sample_row, count, total_count):
    """Attach one allele measurement (count / total_count) to a repertoire sample."""

    row = AllelesSample(allele_id=allele_row.id, sample_id=sample_row.id, patient_id=sample_row.patient_id,
                        hap='geno', kdiff=0.0, count=count, freq_by_clone=1.0, freq_by_seq=1.0,
                        total_count=total_count)
    return db.seed(row)


def add_haplotype_evidence(db, allele_row, sample_row, hap_gene, counts):
    """Attach one HaplotypeEvidence record; counts is carried verbatim by the report."""

    return db.seed(HaplotypeEvidence(allele_id=allele_row.id, sample_id=sample_row.id,
                                     hap_gene=hap_gene, counts=counts))


class SupportReportFixture(unittest.TestCase):
    """Shared case fixture: per-case provider registry plus call and read-back helpers."""

    def setUp(self):
        self._databases = []
        self._original_vdjbase_dbs = dict(backend.vdjbase_dbs)

    def tearDown(self):
        for database in self._databases:
            database.close()
        backend.vdjbase_dbs.clear()
        backend.vdjbase_dbs.update(self._original_vdjbase_dbs)

    def make_database(self):
        """Create one repertoire provider and register its engine for disposal after the case."""

        database = RepertoireDatabase()
        self._databases.append(database)
        return database

    def repertoire_dataset(self, locus='IGH'):
        """Register a repertoire provider under Human.<locus> for run() to look it up by."""

        database = self.make_database()
        backend.vdjbase_dbs.setdefault(SPECIES, {})[locus] = database
        return database

    def support_params(self, read_length=BOTH_READ_LENGTHS, **overrides):
        """Parameters in the shape ReportsRunApi sends: the four registry-declared parameters plus
        the filter parameters apply_rep_filter_params requires. A missing f_gene_types/f_genes/
        f_pseudo_genes key is rejected by that helper with BadRequest (issue #93), not a KeyError."""

        params = {'ambiguous_alleles': 'Include', 'sort_order': 'Locus', 'f_kdiff': '',
                  'read_length': read_length, 'f_gene_types': [], 'f_genes': [],
                  'f_pseudo_genes': False}
        params.update(overrides)
        return params

    def run_report(self, module, rep_samples=None, params=None):
        """Run one of the two registered modules with default (both-read-lengths) parameters."""

        if params is None:
            params = self.support_params()
        return module.run('xls', SPECIES, [], [], [], rep_samples or [], params)

    def run_novel_samples(self, rep_samples=None, params=None):
        return self.run_report(novel_samples, rep_samples=rep_samples, params=params)

    def run_novel_haplotypes(self, rep_samples=None, params=None):
        return self.run_report(novel_haplotypes, rep_samples=rep_samples, params=params)

    def artefact(self, result):
        """The report file send_report's url points at; the link is config plus a unique basename."""

        path = os.path.join(backend.app.config['OUTPUT_PATH'], os.path.basename(result['url']))
        self.assertTrue(os.path.exists(path), "Missing output artefact: %s" % path)
        return path

    def artefact_bytes(self, result):
        with open(self.artefact(result), 'rb') as fo:
            return fo.read()

    def csv_rows(self, result, header=None):
        """Read the report CSV back with every field kept as the exact string written."""

        frame = pd.read_csv(self.artefact(result), dtype=str, keep_default_na=False)
        if header is not None:
            self.assertEqual(list(frame.columns), header)
        return frame.to_dict('records')

    @staticmethod
    def sort_rows(rows):
        """Sort a projection by all its fields; row order inside a dataset is not a contract."""

        return sorted(rows, key=lambda row: tuple(row.values()))


class RegistryResolutionTests(unittest.TestCase):
    """Membership, declared parameters and dispatch wiring, straight from reports.json."""

    def registry(self):
        with open(ROOT / 'api' / 'reports' / 'reports.json') as fo:
            return json.load(fo)['reports']

    def entry(self, name):
        reports = self.registry()
        self.assertIn(name, reports)
        return reports[name]

    def declared_params(self, name):
        return {parameter['id']: parameter for parameter in self.entry(name)['params']}

    def test_declared_formats_and_scope_are_the_novel_support_contract(self):
        for name in ('novel_samples', 'novel_haplotypes'):
            with self.subTest(report=name):
                entry = self.entry(name)
                # Both modules raise BadRequest on anything outside this list, so the catalogue and
                # the implementation must agree or a request name is silently unusable.
                self.assertEqual(entry['format'], ['xls'])
                # filter_params true means the runner adds f_* keys to params before calling run();
                # apply_rep_filter_params requires them, so this flag is load-bearing.
                self.assertTrue(entry['filter_params'])
                self.assertEqual(entry['scope'], ['rep_sample'])

    def test_entries_carry_title_description_and_thumbnail(self):
        expectations = {
            'novel_samples': ('Sample support for novel allele inferences',
                              'Itemises for each AIRR-seq novel inference the samples that support them, with associated read counts'),
            'novel_haplotypes': ('Haplotypes for novel allele inferences',
                                 'Itemises for each novel inference the samples that provide haplotyping evidence'),
        }
        for name, (title, description) in expectations.items():
            entry = self.entry(name)
            self.assertEqual(entry['title'], title)
            self.assertEqual(entry['description'], description)
            self.assertEqual(entry['thumbnail'], 'allele_support.png')

    def test_declared_parameters_are_identical_across_both_reports(self):
        samples_params = self.declared_params('novel_samples')
        haplotypes_params = self.declared_params('novel_haplotypes')
        # The two reports advertise the same four parameters; any divergence would be a catalogue bug.
        self.assertEqual(sorted(samples_params), ['ambiguous_alleles', 'f_kdiff', 'read_length', 'sort_order'])
        self.assertEqual(haplotypes_params, samples_params)

    def test_declared_parameter_types_and_labels(self):
        for name in ('novel_samples', 'novel_haplotypes'):
            params = self.declared_params(name)
            with self.subTest(report=name):
                self.assertEqual(params['ambiguous_alleles']['type'], 'select')
                self.assertEqual(params['ambiguous_alleles']['label'], 'Ambiguous Alleles')
                self.assertEqual(params['sort_order']['type'], 'select')
                self.assertEqual(params['sort_order']['label'], 'Gene Sort Order')
                # f_kdiff is a decimal widget with no static options, mirroring other reports' score filters.
                self.assertEqual(params['f_kdiff']['type'], 'decimal')
                self.assertEqual(params['f_kdiff']['label'], 'Min allele score')
                self.assertNotIn('options', params['f_kdiff'])
                # read_length is deliberately unlabelled in the catalogue; the modules substring-match it.
                self.assertEqual(params['read_length']['type'], 'select')
                self.assertEqual(params['read_length']['label'], '')

    def test_declared_selector_options_are_the_ones_run_compares_for(self):
        for name in ('novel_samples', 'novel_haplotypes'):
            params = self.declared_params(name)
            with self.subTest(report=name):
                # run() only ever tests the read_length substring 'Only', so an option list missing it
                # would make the selector unreachable while still being advertised to users.
                self.assertEqual(params['ambiguous_alleles']['options'], ['Exclude', 'Include'])
                self.assertEqual(params['sort_order']['options'], ['Locus', 'Alphabetic'])
                self.assertEqual(params['read_length']['options'], READ_LENGTH_OPTIONS)

    def test_read_length_options_line_up_with_the_substring_filter(self):
        # run() substring-matches read_length against 'Only'; only the first declared option may
        # contain it, so BOTH_READ_LENGTHS must pass through untouched. The declared option list
        # itself is pinned by test_declared_selector_options_are_the_ones_run_compares_for.
        self.assertIn('Only', ONLY_READ_LENGTHS)
        self.assertNotIn('Only', BOTH_READ_LENGTHS)

    def test_registered_name_resolves_to_the_real_report_module(self):
        for name, module in (('novel_samples', novel_samples), ('novel_haplotypes', novel_haplotypes)):
            resolved = importlib.import_module('api.reports.%s' % name)
            self.assertIs(resolved, module)

    def test_run_signature_matches_the_celery_dispatch_contract(self):
        # extensions.run_report imports api.reports.<name> and calls
        # runner.run(format, species, genomic_datasets, genomic_samples, rep_datasets, rep_samples, params).
        expected = ['format', 'species', 'genomic_datasets', 'genomic_samples', 'rep_datasets',
                    'rep_samples', 'params']
        for module in (novel_samples, novel_haplotypes):
            self.assertEqual(list(inspect.signature(module.run).parameters), expected)


class SupportReportValidationTests(SupportReportFixture):
    """run() rejects unsupported formats and unusable sample selections before any grouping happens."""

    def test_invalid_formats_are_rejected(self):
        # The registry-advertised 'xls' is the only accepted value; case, other spreadsheet suffixes
        # and the empty string are not. The check runs before any provider lookup.
        for module in (novel_samples, novel_haplotypes):
            for bad_format in ('XLS', 'xlsx', 'pdf', 'html', 'CSV', ''):
                with self.subTest(report=module.__name__, format=bad_format):
                    with self.assertRaises(BadRequest) as ctx:
                        module.run(bad_format, SPECIES, [], [], ['IGH'], [sample_dict()],
                                   self.support_params())
                    self.assertEqual(ctx.exception.description, 'Invalid format requested')

    def test_empty_selection_produces_an_empty_artefact(self):
        # write_csv returns without writing when rows are empty, so an empty selection is a 0-byte
        # file — not even a header row. Distinct from sequence_search's placeholder behaviour; pinned
        # here as the contract for these two reports.
        for module, _header, attachment in REPORT_CASES:
            result = self.run_report(module)
            self.assertEqual(result['status'], 'ok')
            self.assertEqual(result['filename'], attachment)
            self.assertEqual(self.artefact_bytes(result), b'')

    def test_unselected_sample_names_produce_an_empty_artefact(self):
        # A selection naming samples that no dataset carries contributes nothing to any block.
        db = self.repertoire_dataset()
        seed_support_subject(db, [('S1', 'full')])
        rep_samples = [sample_dict(name='NOPE')]
        for module, _header, attachment in REPORT_CASES:
            result = self.run_report(module, rep_samples=rep_samples)
            self.assertEqual(result['status'], 'ok')
            self.assertEqual(self.artefact_bytes(result), b'')


class NovelSamplesContentTests(SupportReportFixture):
    """Row content for novel_samples; every expectation below is derived from the docstring tables."""

    def seed_baseline(self, db, extra_assignments=()):
        """Seed the shared dataset: see the module docstring's allele table for the derivation.

        extra_assignments adds further (sample_name, read_length_protocol) pairs to the same seeding
        call, so scenarios needing a third sample do not duplicate study/patient rows."""

        samples = seed_support_subject(db, [('S1', 'full'), ('S2', 'short')] + list(extra_assignments))
        gene_v = make_gene(db, 'IGHV3-20', gene_type='V')
        gene_j = make_gene(db, 'IGHJ4', gene_type='J')
        gene_d = make_gene(db, 'IGHD5-18', gene_type='D', pseudo_gene=True)

        nov1 = make_allele(db, gene_v, 'IGHV3-20*NOV1', novel=True)
        add_allele_sample(db, nov1, samples['S1'], count=5, total_count=9)
        # Control: a non-novel allele on the same sample must never surface.
        control = make_allele(db, gene_v, 'IGHV3-20*01', novel=False)
        add_allele_sample(db, control, samples['S1'], count=7, total_count=21)
        # Pseudo-gene measurement: excluded by the default falsy f_pseudo_genes filter.
        pse = make_allele(db, gene_d, 'IGHD5-18*PSE', novel=True)
        add_allele_sample(db, pse, samples['S1'], count=1, total_count=4)
        # Short-read inference: survives the default run, drops under read_length 'Only'.
        nov2 = make_allele(db, gene_j, 'IGHJ4*NOV2', novel=True)
        add_allele_sample(db, nov2, samples['S2'], count=3, total_count=6)

        return {'samples': samples, 'genes': (gene_v, gene_j, gene_d),
                'nov1': nov1, 'control': control, 'pse': pse, 'nov2': nov2}

    def run_baseline(self, db, **param_overrides):
        """Run against the baseline dataset with both samples selected."""

        rep_samples = [sample_dict(name='S1', dataset='IGH'), sample_dict(name='S2', dataset='IGH')]
        return self.run_novel_samples(rep_samples=rep_samples, params=self.support_params(**param_overrides))

    def test_default_selection_returns_exactly_the_novel_rows(self):
        db = self.repertoire_dataset()
        self.seed_baseline(db)
        rows = self.csv_rows(self.run_baseline(db), header=CSV_HEADER_NOVEL_SAMPLES)
        # Both read lengths are included by default, so protocol length does not gate anything here.
        expected = sorted([
            {'name': 'IGHV3-20*NOV1', 'sample': 'S1', 'novel_count': '5', 'total_count': '9'},
            {'name': 'IGHJ4*NOV2', 'sample': 'S2', 'novel_count': '3', 'total_count': '6'},
        ], key=lambda row: tuple(row.values()))
        self.assertEqual(self.sort_rows(rows), expected)

    def test_read_length_filter_keeps_only_full_length_inferences(self):
        db = self.repertoire_dataset()
        self.seed_baseline(db)
        rows = self.csv_rows(self.run_baseline(db, read_length=ONLY_READ_LENGTHS),
                             header=CSV_HEADER_NOVEL_SAMPLES)
        # Only S1's protocol is 'full', so only its novel inference survives; IGHJ4*NOV2 came from the
        # short-read sample and must be absent.
        self.assertEqual(rows, [
            {'name': 'IGHV3-20*NOV1', 'sample': 'S1', 'novel_count': '5', 'total_count': '9'},
        ])

    def test_protocol_value_matching_is_case_insensitive(self):
        db = self.repertoire_dataset()
        seeded = self.seed_baseline(db, extra_assignments=[('S3', 'FULL')])
        gene_j5 = make_gene(db, 'IGHJ5', gene_type='J')
        novel_s3 = make_allele(db, gene_j5, 'IGHJ5*NOV3', novel=True)
        add_allele_sample(db, novel_s3, seeded['samples']['S3'], count=2, total_count=5)

        rep_samples = [sample_dict(name=name, dataset='IGH') for name in ('S1', 'S2', 'S3')]
        rows = self.csv_rows(self.run_novel_samples(rep_samples, params=self.support_params(
            read_length=ONLY_READ_LENGTHS)), header=CSV_HEADER_NOVEL_SAMPLES)
        # S1 ('full') and S3 ('FULL') both pass the case-insensitive protocol comparison (the filter
        # renders as lower(col) LIKE lower('full'), an equality test with no wildcards); S2 ('short')
        # does not. A fixture bug here would silently drop the row instead of failing.
        expected = sorted([
            {'name': 'IGHV3-20*NOV1', 'sample': 'S1', 'novel_count': '5', 'total_count': '9'},
            {'name': 'IGHJ5*NOV3', 'sample': 'S3', 'novel_count': '2', 'total_count': '5'},
        ], key=lambda row: tuple(row.values()))
        self.assertEqual(self.sort_rows(rows), expected)

    def test_gene_name_filter_restricts_output(self):
        db = self.repertoire_dataset()
        self.seed_baseline(db)
        rows = self.csv_rows(self.run_baseline(db, f_genes=['IGHJ4']), header=CSV_HEADER_NOVEL_SAMPLES)
        self.assertEqual(rows, [
            {'name': 'IGHJ4*NOV2', 'sample': 'S2', 'novel_count': '3', 'total_count': '6'},
        ])

    def test_gene_type_filter_restricts_output(self):
        db = self.repertoire_dataset()
        self.seed_baseline(db)
        rows = self.csv_rows(self.run_baseline(db, f_gene_types=['V']), header=CSV_HEADER_NOVEL_SAMPLES)
        # V-type genes carry both novel and control alleles; only the novel one is ever reported.
        self.assertEqual(rows, [
            {'name': 'IGHV3-20*NOV1', 'sample': 'S1', 'novel_count': '5', 'total_count': '9'},
        ])

    def test_pseudo_genes_are_excluded_by_default(self):
        db = self.repertoire_dataset()
        self.seed_baseline(db)
        result = self.run_baseline(db, f_genes=['IGHD5-18'])
        # apply_rep_filter_params filters pseudo_gene == 0 whenever f_pseudo_genes is falsy, so the
        # whole IGHD5-18 gene disappears from wanted_genes and its novel inference with it. The empty
        # row list means write_csv writes nothing, so this pins a 0-byte artefact rather than a
        # header-only file.
        self.assertEqual(self.artefact_bytes(result), b'')

    def test_pseudo_genes_are_included_when_requested(self):
        db = self.repertoire_dataset()
        self.seed_baseline(db)
        rows = self.csv_rows(self.run_baseline(db, f_genes=['IGHD5-18'], f_pseudo_genes=True),
                             header=CSV_HEADER_NOVEL_SAMPLES)
        self.assertEqual(rows, [
            {'name': 'IGHD5-18*PSE', 'sample': 'S1', 'novel_count': '1', 'total_count': '4'},
        ])

    def test_multi_dataset_run_emits_dataset_blocks_in_selection_order(self):
        # run() groups rep_samples by dataset and iterates the dict in first-appearance order, so
        # blocks follow selection. One novel per dataset keeps row positions deterministic; within a
        # block no ordering claim is made (no ORDER BY).
        database_igh = self.repertoire_dataset(locus='IGH')
        samples_igh = seed_support_subject(database_igh, [('S1', 'full')])
        novel_igh = make_allele(database_igh, make_gene(database_igh, 'IGHV3-20'), 'IGHV3-20*NOV1', novel=True)
        add_allele_sample(database_igh, novel_igh, samples_igh['S1'], count=2, total_count=8)

        database_igk = self.repertoire_dataset(locus='IGK')
        samples_igk = seed_support_subject(database_igk, [('K1', 'short')])
        novel_igk = make_allele(database_igk, make_gene(database_igk, 'IGKC'), 'IGKC*NOV3', novel=True)
        add_allele_sample(database_igk, novel_igk, samples_igk['K1'], count=4, total_count=7)

        rep_samples = [sample_dict(name='S1', dataset='IGH'), sample_dict(name='K1', dataset='IGK')]
        rows = self.csv_rows(self.run_novel_samples(rep_samples=rep_samples),
                             header=CSV_HEADER_NOVEL_SAMPLES)
        self.assertEqual(rows, [
            {'name': 'IGHV3-20*NOV1', 'sample': 'S1', 'novel_count': '2', 'total_count': '8'},
            {'name': 'IGKC*NOV3', 'sample': 'K1', 'novel_count': '4', 'total_count': '7'},
        ])


class NovelHaplotypesContentTests(SupportReportFixture):
    """Row content for novel_haplotypes, derived by hand from the evidence records seeded below."""

    def seed_baseline(self, db, extra_assignments=()):
        """Seed the shared dataset; see the module docstring for the counts derivation.

        The novel at S1 carries a canonical (single space before the paren) counts string whose suffix
        is already uppercase, so its attribution fires: novel 4, total 4+2. The deletion novel is
        seeded as 'IGHD5-18*Del' — the uppercased suffix tested by the report is 'DEL', but the counts
        spell it '*Del', and the match is case-sensitive, so its record attributes nothing (novel 0)
        while still totalling 3+2."""

        samples = seed_support_subject(db, [('S1', 'full'), ('S2', 'short')] + list(extra_assignments))
        gene_v = make_gene(db, 'IGHV3-20', gene_type='V')
        gene_d = make_gene(db, 'IGHD5-18', gene_type='D')

        nov1 = make_allele(db, gene_v, 'IGHV3-20*NOV1', novel=True)
        add_allele_sample(db, nov1, samples['S1'], count=4, total_count=8)
        add_haplotype_evidence(db, nov1, samples['S1'], 'IGHV3-20', 'IGHV3-20*NOV1 (4), IGHK*02 (2)')

        del_novel = make_allele(db, gene_d, 'IGHD5-18*Del', novel=True)
        add_allele_sample(db, del_novel, samples['S2'], count=3, total_count=6)
        add_haplotype_evidence(db, del_novel, samples['S2'], 'IGHD5-18', 'IGHD5-18*Del (3), IGHV3-20*01 (2)')

        return {'samples': samples, 'nov1': nov1, 'del': del_novel}

    def run_baseline(self, db, **param_overrides):
        rep_samples = [sample_dict(name='S1', dataset='IGH'), sample_dict(name='S2', dataset='IGH')]
        return self.run_novel_haplotypes(rep_samples=rep_samples, params=self.support_params(**param_overrides))

    def test_default_selection_returns_both_haplotype_rows(self):
        db = self.repertoire_dataset()
        self.seed_baseline(db)
        rows = self.sort_rows(self.csv_rows(self.run_baseline(db), header=CSV_HEADER_NOVEL_HAPLOTYPES))
        expected = sorted([
            {'name': 'IGHV3-20*NOV1', 'sample': 'S1', 'hap_gene': 'IGHV3-20',
             'counts': 'IGHV3-20*NOV1 (4), IGHK*02 (2)', 'novel_count': '4', 'total_count': '6'},
            # novel_count 0 despite the counts naming this allele: see the seed_baseline docstring.
            {'name': 'IGHD5-18*Del', 'sample': 'S2', 'hap_gene': 'IGHD5-18',
             'counts': 'IGHD5-18*Del (3), IGHV3-20*01 (2)', 'novel_count': '0', 'total_count': '5'},
        ], key=lambda row: tuple(row.values()))
        self.assertEqual(rows, expected)

    def test_read_length_filter_excludes_short_read_evidence(self):
        db = self.repertoire_dataset()
        self.seed_baseline(db)
        rows = self.csv_rows(self.run_baseline(db, read_length=ONLY_READ_LENGTHS),
                             header=CSV_HEADER_NOVEL_HAPLOTYPES)
        # S2 is short-read, so its evidence record must not appear even though the novel has one.
        self.assertEqual(rows, [
            {'name': 'IGHV3-20*NOV1', 'sample': 'S1', 'hap_gene': 'IGHV3-20',
             'counts': 'IGHV3-20*NOV1 (4), IGHK*02 (2)', 'novel_count': '4', 'total_count': '6'},
        ])

    def test_novel_without_haplotype_evidence_produces_empty_artefact(self):
        # The report starts from novel alleles with measurements; a novel with no evidence record
        # contributes no rows at all, and write_csv leaves the artefact empty.
        db = self.repertoire_dataset()
        samples = seed_support_subject(db, [('S1', 'full')])
        novel = make_allele(db, make_gene(db, 'IGHV3-20'), 'IGHV3-20*NOV1', novel=True)
        add_allele_sample(db, novel, samples['S1'], count=4, total_count=8)

        result = self.run_novel_haplotypes([sample_dict(name='S1')])
        self.assertEqual(result['status'], 'ok')
        self.assertEqual(result['filename'], NOVEL_HAPLOTYPES_ATTACHMENT)
        self.assertEqual(self.artefact_bytes(result), b'')

    def test_evidence_without_measurement_does_not_surface_the_novel(self):
        # The novels query joins AllelesSample, so an evidence record alone can never bring a novel
        # into the report — even when its sample is otherwise in play.
        db = self.repertoire_dataset()
        seeded = self.seed_baseline(db)
        orphan_allele = make_allele(db, make_gene(db, 'IGHK', gene_type='K'), 'IGHK*NOV2', novel=True)
        add_haplotype_evidence(db, orphan_allele, seeded['samples']['S1'], 'IGHK', 'IGHK*NOV2 (5), IGHV4-39*01 (2)')

        rows = self.csv_rows(self.run_baseline(db), header=CSV_HEADER_NOVEL_HAPLOTYPES)
        names = sorted(row['name'] for row in rows)
        self.assertEqual(names, ['IGHD5-18*Del', 'IGHV3-20*NOV1'])

    def test_evidence_from_unselected_samples_is_excluded(self):
        # Per-novel evidence queries filter on the selected sample names; an evidence record hanging
        # off a sample nobody selected contributes nothing, and no duplicate row appears.
        db = self.repertoire_dataset()
        seeded = self.seed_baseline(db, extra_assignments=[('S3', 'short')])
        add_haplotype_evidence(db, seeded['nov1'], seeded['samples']['S3'], 'IGHV3-20',
                               'IGHV3-20*NOV1 (9), IGHK*01 (1)')

        rows = self.csv_rows(self.run_baseline(db), header=CSV_HEADER_NOVEL_HAPLOTYPES)
        self.assertEqual(len(rows), 2)
        self.assertNotIn('S3', [row['sample'] for row in rows])

    def test_each_evidence_record_gets_its_own_row(self):
        # Evidence records are enumerated per novel, not aggregated or deduplicated: two records on
        # the same novel produce two independent result rows carrying their own counts strings.
        db = self.repertoire_dataset()
        seeded = self.seed_baseline(db)
        add_haplotype_evidence(db, seeded['nov1'], seeded['samples']['S1'], 'IGHV3-20',
                               'IGHV3-20*NOV1 (2), IGHK*03 (1)')

        rows = self.csv_rows(self.run_baseline(db), header=CSV_HEADER_NOVEL_HAPLOTYPES)
        novel_rows = [row for row in rows if row['name'] == 'IGHV3-20*NOV1']
        # Attribution fires on both records, so both carry novel counts; totals differ per record.
        self.assertEqual(sorted((row['counts'], row['novel_count'], row['total_count'])
                                for row in novel_rows), [
            ('IGHV3-20*NOV1 (2), IGHK*03 (1)', '2', '3'),
            ('IGHV3-20*NOV1 (4), IGHK*02 (2)', '4', '6'),
        ])


class HaplotypeCountsParseTests(SupportReportFixture):
    """Derivation of novel_count / total_count from the counts string, case by case.

    Each case seeds one dataset holding one novel with measurements and exactly one evidence record;
    the run selects that sample, so every expected value comes straight from the docstring table.
    Malformed cases additionally capture stdout to pin that the diagnostic is printed before the
    counters are zeroed — dropping a row silently would be worse than losing its diagnostics, but
    the row itself is still emitted.
    """

    COUNTS_CASES = [
        # (counts string, expected novel_count, expected total_count, expects stdout diagnostic)
        ('IGHV3-20*NOV1 (4), IGHK*02 (2)', '4', '6', False),
        ('IGHV3-20*NOV1(7), IGHD5-18*Del (1)', '0', '8', False),
        ('IGHV3-20*NOV1  (4,5), IGHK*02 (2)', '5', '7', False),
        ('IGHV3-20*NOV1  (3,8,10)', '10', '10', False),
        ('IGHV3-20*NOV1', '0', '0', True),
        ('IGHV3-20*NOV1 (x)', '0', '0', True),
        ('IGHV3-20*NOV1 (4), BAD', '0', '4', True),
        # Case-sensitive suffix match: the counts name the same allele, but lowercase.
        ('IGHV3-20*nov1 (4), IGHK*02 (2)', '0', '6', False),
    ]

    def seed_counts_case(self, counts_string):
        db = self.repertoire_dataset()
        samples = seed_support_subject(db, [('S1', 'full')])
        novel = make_allele(db, make_gene(db, 'IGHV3-20'), 'IGHV3-20*NOV1', novel=True)
        add_allele_sample(db, novel, samples['S1'], count=4, total_count=8)
        add_haplotype_evidence(db, novel, samples['S1'], 'IGHV3-20', counts_string)
        return db, samples['S1']

    def test_counts_strings_parse_as_derived(self):
        for counts_string, novel_count, total_count, expects_print in self.COUNTS_CASES:
            with self.subTest(counts=counts_string):
                _db, sample = self.seed_counts_case(counts_string)
                stdout = io.StringIO()
                redirector = contextlib.redirect_stdout(stdout) if expects_print else contextlib.nullcontext()
                with redirector:
                    result = self.run_novel_haplotypes([sample_dict(name='S1')])
                rows = self.csv_rows(result, header=CSV_HEADER_NOVEL_HAPLOTYPES)
                self.assertEqual(len(rows), 1)
                row = rows[0]
                # The raw counts string is carried through verbatim, whatever the parse produced.
                self.assertEqual(row['counts'], counts_string)
                self.assertEqual(row['novel_count'], novel_count)
                self.assertEqual(row['total_count'], total_count)
                if expects_print:
                    self.assertIn('Error in parsing haplotype counts', stdout.getvalue())
                    self.assertIn(counts_string, stdout.getvalue())

    def test_malformed_record_does_not_disturb_healthy_siblings(self):
        # The handler is scoped to one evidence record per iteration, so a malformed record under the
        # same novel leaves its healthy sibling untouched.
        db = self.repertoire_dataset()
        samples = seed_support_subject(db, [('S1', 'full'), ('S2', 'short')])
        novel = make_allele(db, make_gene(db, 'IGHV3-20'), 'IGHV3-20*NOV1', novel=True)
        add_allele_sample(db, novel, samples['S1'], count=4, total_count=8)
        add_allele_sample(db, novel, samples['S2'], count=3, total_count=6)
        add_haplotype_evidence(db, novel, samples['S1'], 'IGHV3-20', 'IGHV3-20*NOV1 (4), IGHK*02 (2)')
        add_haplotype_evidence(db, novel, samples['S2'], 'IGHV3-20', 'IGHV3-20*NOV1 (x)')

        stdout = io.StringIO()
        with contextlib.redirect_stdout(stdout):
            result = self.run_novel_haplotypes([sample_dict(name='S1'), sample_dict(name='S2')])
        rows = self.csv_rows(result, header=CSV_HEADER_NOVEL_HAPLOTYPES)
        by_sample = {row['sample']: row for row in rows}
        self.assertEqual(by_sample['S1']['novel_count'], '4')
        self.assertEqual(by_sample['S1']['total_count'], '6')
        # Malformed record: novel_count zeroed; no element ever completed, so total stays 0 too.
        self.assertEqual(by_sample['S2']['novel_count'], '0')
        self.assertEqual(by_sample['S2']['total_count'], '0')
        self.assertIn('Error in parsing haplotype counts', stdout.getvalue())

    def test_partial_totals_survive_a_later_malformed_element(self):
        # Pin the asymmetric handler behaviour directly: one record accumulates total 4 and attributes
        # novel 4 from its first element, then fails on the second; the emitted row carries
        # novel_count 0 with total_count still 4 — not zeroed alongside it.
        _db, sample = self.seed_counts_case('IGHV3-20*NOV1 (4), BAD')
        stdout = io.StringIO()
        with contextlib.redirect_stdout(stdout):
            result = self.run_novel_haplotypes([sample_dict(name='S1')])
        self.assertIn('Error in parsing haplotype counts', stdout.getvalue())
        row = self.csv_rows(result, header=CSV_HEADER_NOVEL_HAPLOTYPES)[0]
        self.assertEqual((row['novel_count'], row['total_count']), ('0', '4'))


class DocumentedNoOpParametersTests(SupportReportFixture):
    """Advertised parameters that produce no observable effect on either report.

    ``ambiguous_alleles``, ``sort_order`` and ``f_kdiff`` are declared in the catalogue but neither
    module reads them, so these tests pin the resulting behaviour as current — reference behaviour,
    not approved behaviour; adjudicating what they *should* do is deferred to a follow-up issue.
    """

    def seed_shared_dataset(self):
        """Seed one dataset with novel alleles that both reports can itemise."""

        db = self.repertoire_dataset()
        samples = seed_support_subject(db, [('S1', 'full'), ('S2', 'short')])
        gene_v = make_gene(db, 'IGHV3-20', gene_type='V')
        gene_j = make_gene(db, 'IGHJ4', gene_type='J')

        nov1 = make_allele(db, gene_v, 'IGHV3-20*NOV1', novel=True)
        add_allele_sample(db, nov1, samples['S1'], count=4, total_count=8)
        add_haplotype_evidence(db, nov1, samples['S1'], 'IGHV3-20', 'IGHV3-20*NOV1 (4), IGHK*02 (2)')

        nov2 = make_allele(db, gene_j, 'IGHJ4*NOV2', novel=True)
        add_allele_sample(db, nov2, samples['S2'], count=3, total_count=6)
        add_haplotype_evidence(db, nov2, samples['S2'], 'IGHJ4', 'IGHJ4*NOV2 (3), IGHV5-51*01 (1)')

        rep_samples = [sample_dict(name='S1'), sample_dict(name='S2')]
        return db, samples, nov1, nov2, rep_samples

    def report_rows(self, module, rep_samples, params, header):
        result = self.run_report(module, rep_samples=rep_samples, params=params)
        return self.csv_rows(result, header=header)

    def compare_across_reports(self, baseline_params, variant_params):
        """Run both reports with baseline and variant parameters; assert identical sorted rows."""

        _db, _samples, _nov1, _nov2, rep_samples = self.seed_shared_dataset()
        for module, header, _attachment in REPORT_CASES:
            baseline = self.sort_rows(
                self.report_rows(module, rep_samples, self.support_params(**baseline_params), header))
            variant = self.sort_rows(
                self.report_rows(module, rep_samples, self.support_params(**variant_params), header))
            self.assertEqual(baseline, variant,
                             "%s changed output for %s" % (baseline_params, module.__name__))

    def test_ambiguous_alleles_is_not_applied(self):
        self.compare_across_reports({}, {'ambiguous_alleles': 'Exclude'})

    def test_f_kdiff_is_never_applied(self):
        # A decimal filter that both modules ignore; three values spanning empty, mid-range and zero.
        self.compare_across_reports({}, {'f_kdiff': '5.5'})
        self.compare_across_reports({}, {'f_kdiff': '0'})

    def test_sort_order_does_not_change_membership(self):
        # sort_order reaches gene ordering inside apply_rep_filter_params only; neither report sorts
        # its result rows, and wanted_genes is an IN list, so membership is identical for both options.
        self.compare_across_reports({}, {'sort_order': 'Alphabetic'})

    def test_genomic_inputs_and_rep_datasets_are_ignored(self):
        # Both reports are scoped to rep_sample: populated genomic inputs and a rep_datasets entry
        # must not add or remove rows anywhere in the output.
        _db, _samples, _nov1, _nov2, rep_samples = self.seed_shared_dataset()
        params = self.support_params()
        for module, header, _attachment in REPORT_CASES:
            baseline = self.sort_rows(self.report_rows(module, rep_samples, params, header))
            populated = self.sort_rows(
                self.csv_rows(module.run('xls', SPECIES, ['GDS1'], [{'sample_name': 'GS1'}],
                                         [{'dataset': 'IGH'}], rep_samples, params), header=header))
            self.assertEqual(baseline, populated, "%s ignored its genomic inputs" % module.__name__)


class ArtefactContractTests(SupportReportFixture):
    """What lands on disk: attachment metadata and exact field rendering."""

    def seed_baseline(self):
        db = self.repertoire_dataset()
        samples = seed_support_subject(db, [('S1', 'full')])
        novel = make_allele(db, make_gene(db, 'IGHV3-20'), 'IGHV3-20*NOV1', novel=True)
        add_allele_sample(db, novel, samples['S1'], count=9, total_count=12)
        add_haplotype_evidence(db, novel, samples['S1'], 'IGHV3-20', 'IGHV3-20*NOV1 (4), IGHK*02 (2)')
        return db

    def test_attachment_metadata_for_each_report(self):
        self.seed_baseline()
        rep_samples = [sample_dict(name='S1')]
        for module, _header, attachment in REPORT_CASES:
            with self.subTest(report=module.__name__):
                result = self.run_report(module, rep_samples=rep_samples)
                self.assertEqual(result['status'], 'ok')
                # attachment_filename is metadata only; the url points at the unique temp basename.
                self.assertEqual(result['filename'], attachment)
                link = backend.app.config['OUTPUT_REPORT_LINK']
                self.assertTrue(result['url'].startswith(link))
                artefact_path = self.artefact(result)
                self.assertEqual(os.path.basename(result['url']), os.path.basename(artefact_path))
                # The registry declares only 'xls' while both modules write CSV artefacts under a
                # '.csv' suffix; pinned here as the current contract, not silently fixed.
                self.assertTrue(artefact_path.endswith('.csv'))

    def test_integer_counts_render_without_decimal_point(self):
        # Neither report emits float output: counts are Integer columns written plainly. If this ever
        # fails the row contract gained a float column and tolerance policy must be revisited with it.
        self.seed_baseline()
        rows = self.csv_rows(self.run_novel_samples([sample_dict(name='S1')]),
                             header=CSV_HEADER_NOVEL_SAMPLES)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]['novel_count'], '9')
        self.assertEqual(rows[0]['total_count'], '12')
        for field in ('novel_count', 'total_count'):
            self.assertNotIn('.', rows[0][field])

    def test_counts_column_round_trips_verbatim_through_csv_quoting(self):
        # The counts field contains commas, so the CSV writer must quote it and pandas must read it
        # back verbatim; asserting against raw bytes pins both sides of that round trip.
        self.seed_baseline()
        result = self.run_novel_haplotypes([sample_dict(name='S1')])
        counts_string = 'IGHV3-20*NOV1 (4), IGHK*02 (2)'
        raw_bytes = self.artefact_bytes(result)
        quoted = ('"%s"' % counts_string).encode('utf-8')
        self.assertIn(quoted, raw_bytes)
        rows = self.csv_rows(result, header=CSV_HEADER_NOVEL_HAPLOTYPES)
        self.assertEqual(rows[0]['counts'], counts_string)


if __name__ == '__main__':
    unittest.main()
