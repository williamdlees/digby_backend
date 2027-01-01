"""Registered sequence-search report contract.

Issue #37 (python-314-regression-buildout, ticket 10): prove that the registered sequence-search
report finds real matches in real datasets by exercising run() directly against in-memory databases
built from synthetic rows through the real models — real allele selection, real filtering and real
global sequence alignment, with no mocked computation output. api/reports/reports.json decides what
is in scope (see tests/unit/test_report_scope.py); this module resolves the one matching entry from
the live catalogue and exercises it, so a report added to or dropped from reports.json cannot drift
past the suite silently. Unregistered legacy report implementations stay out of scope per
tests/README.md.

Hand-derived dataset (species 'Human', chain 'IGH'):

    TARGET      = 'ACGTACGTAACGTTTGTACA'   length 20 -> threshold len*0.9 = 18.0
    NEAR_MATCH  = 'ACGTAGGTAACGTTTGTACA'   one substitution (index 5, C->G)
    TWO_SUBSTITUTIONS = 'ACGTAGGTTACGTTTGTACA'   two substitutions (indices 5 and 8)
    SHORT_PREFIX= 'ACGTACGTA'             a truncated target-length-9 candidate

    globalms scores with match=+1, mismatch=-0.5, gap open/close=-0.5 each and end gaps -0.1:

      exact match            score = L                     (20 -> 20.0)
      one substitution       score = (L-1)*1 - 0.5         (= L - 1.5; 20 -> 18.5, 15 -> 13.5)
      two substitutions      score <= L - 2*0.5 - 2*1      (<= 17 for L=20; observed 17.0)

    Both substitution-only bounds hold for any alignment Biopython could return, because at most
    L-1 columns of an alignment can be mismatches at one substitution each: so a two-substitution
    candidate is provably below the threshold here without needing to know which optimal alignment
    wins. Verified exhaustively over all 20 positions for NEAR_MATCH (all 18.5) before being used.

    Threshold boundary case: BOUNDARY_TARGET = 'ACGTACGTAACGTTT' (length 15, threshold 13.5) with
    candidate BOUNDARY_MATCH = 'CCGTACGTAACGTTT' scores exactly 13.5 — the >= comparison must admit a
    score that equals the threshold, which is the one contract the threshold arithmetic cannot show
    on its own. test_score_equal_to_the_threshold_is_reported pins it.

Case normalisation: run() lowercases the target unconditionally (line 118) and lowercases genomic
sequences (line 105), but left stored allele sequences verbatim apart from dot removal. Stored
allele rows are therefore mixed-case in general, so an uppercase candidate silently scored around
-4.8 against a lowercase target instead of matching — the search returned no results for data that
did contain the sequence. Issue #37 fixed line 63 to lower() as its genomic sibling already did
(the same normalization appears in db/vdjbase_reference.py::read_reference and db/imgt_ref.py). The
uppercase regression tests below pin that behaviour; they fail against the pre-fix code, so the fix
is verified rather than assumed.

Attachment name: send_report's third argument is only attachment metadata, but it is what the client
receives as the download name, so it has to agree with the bytes written. A hardcoded '.csv' named an
HTML report as a spreadsheet, and f'sequence_search.{format}' then repeated the mistake on the other
side by claiming '.xls' while writing comma-separated text. Issue #94 settled the direction (name the
artefact '.csv' and leave the CSV writer alone), so the extension now follows the artefact rather than
the requested format: 'sequence_search.html' and 'sequence_search.csv'. test_attachment_names_
match_the_bytes_written pins both the names and the content each one claims.

Scores that are not exactly representable as written floats are never compared by value. A
truncated candidate aligns with end-gap penalties and scored 7.5000000000000036 rather than 7.5;
gapped alignments generally produce such values, so those cases assert membership in the result set
and ordering instead. Values that are exactly representable (20.0, 18.5, 13.5) are asserted exactly,
with no tolerance — per tests/README.md these are discrete rendered results, not approximate ones.

Ordering: results are sorted by score descending with Python's stable sort, and the queries carry no
ORDER BY, so equal scores keep insertion order (dataset iteration then row order). Tests assert top
row membership plus sorted score sets where the order is not itself a contract; the threshold-boundary
and exact-match tests that need position assertions read them out explicitly.

What the artifacts carry is derived, not copied: 'Allele Sequence' in both output formats is the
stored sequence after dot removal and lowercasing (so it is case-insensitive by construction), and
each HTML result header repeats its dataset per entry as '<type> <dataset> <allele name> (<n>
appearances)' joined with '; '. Assertions below spell those out rather than asserting only that a
report was produced.

Row builders take an explicit seq because the generic fixture helper's hard-coded 'ATCG' would make
every candidate identical to the target and could not distinguish scoring rules from luck. Genomic
sequence types default to 'V-REGION' rather than the plain 'REGION' string, because this report
filters on an IN list of three suffixed types while the genotype assembly helper used '%REGION%';
that difference is pinned by its own test.
"""

import importlib
import inspect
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

from api.reports import sequence_search  # noqa: E402
from db.genomic_airr_model import DataPro as GenomicDataPro  # noqa: E402
from db.genomic_airr_model import Patient as GenomicPatient, SeqProtocol as GenomicSeqProtocol  # noqa: E402
from db.genomic_airr_model import Sample as GenomicSample, Study as GenomicStudy  # noqa: E402
from db.genomic_airr_model import TissuePro as GenomicTissuePro  # noqa: E402
from db.genomic_db import Base as GenomicBase  # noqa: E402
from db.genomic_db import Gene as GenomicGene, SampleSequence as GenomicSampleSequence  # noqa: E402
from db.genomic_db import Sequence as GenomicSequence  # noqa: E402
from db.vdjbase_airr_model import DataPro, Patient, Sample, SeqProtocol, Study, TissuePro  # noqa: E402
from db.vdjbase_model import Allele, AllelesSample, Base, Gene  # noqa: E402

TARGET = 'ACGTACGTAACGTTTGTACA'
NEAR_MATCH = TARGET[:5] + 'G' + TARGET[6:]
TWO_SUBSTITUTIONS = NEAR_MATCH[:8] + 'T' + NEAR_MATCH[9:]
SHORT_PREFIX = TARGET[:9]
BOUNDARY_TARGET = TARGET[:15]           # length 15, so the threshold is 0.9 * 15 = 13.5
BOUNDARY_MATCH = 'C' + BOUNDARY_TARGET[1:]  # one substitution against it scores exactly that
CSV_HEADER = ['Score', 'Dataset', 'Type', 'Gene', 'Allele', 'Appearances', 'Allele Sequence',
              'Target Sequence']


def sample_dict(name='S1', dataset='IGH'):
    """A repertoire sample dict exactly as ReportsRunApi hands one to the runner."""

    return {'sample_name': name, 'dataset': dataset, 'pcr_target_locus': dataset}


def genomic_sample_dict(name='G1', dataset='IGH'):
    """A genomic sample dict: collate_gen_samples reads 'dataset' and nothing else."""

    return {'sample_name': name, 'dataset': dataset}


# The genomic searches below inspect a single sample; run() routes on the dataset named by each dict.
GENOMIC_SAMPLES = [genomic_sample_dict(name='G1')]


class InMemoryDatabase:
    """Stand-in for the deployed content provider that run() consumes.

    One engine per instance owns a private in-memory SQLite database created from the shared model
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
        # each seeded sample hangs off its own study/patient (see seed_repertoire_subject); these
        # three join rows are shared.
        self._join_ids = {row.__table__.name: row.id for row in
                          (self.seed(SeqProtocol()), self.seed(TissuePro()), self.seed(DataPro()))}

    def join_ids(self):
        return dict(self._join_ids)


class GenomicDatabase(InMemoryDatabase):
    """The genomic equivalent: separate model classes, and no geno_detection column on Sample."""

    def __init__(self):
        super().__init__(GenomicBase)
        self._join_ids = {row.__table__.name: row.id for row in
                          (self.seed(GenomicSeqProtocol()), self.seed(GenomicTissuePro()),
                           self.seed(GenomicDataPro()))}

    def join_ids(self):
        return dict(self._join_ids)


def seed_repertoire_subject(db, sample_names):
    """Wire the study/patient/sample rows Sample requires; returns {sample_name: Sample}."""

    join_ids = db.join_ids()
    study_row = db.seed(Study(study_name='DIGBY_STUDY'))
    patient_row = db.seed(Patient(patient_name=sample_names[0], study_id=study_row.id))
    return {name: db.seed(Sample(sample_name=name, study_id=study_row.id, patient_id=patient_row.id,
                                 seq_protocol_id=join_ids['seq_protocol'], tissue_pro_id=join_ids['tissue_pro'],
                                 data_pro_id=join_ids['data_pro'])) for name in sample_names}


def seed_genomic_subject(db, sample_names):
    """The genomic equivalent: separate model classes, and no geno_detection column on Sample."""

    join_ids = db.join_ids()
    study_row = db.seed(GenomicStudy(study_name='DIGBY_STUDY'))
    patient_row = db.seed(GenomicPatient(patient_name=sample_names[0], study_id=study_row.id))

    samples = {}
    for name in sample_names:
        samples[name] = db.seed(GenomicSample(
            sample_name=name, study_id=study_row.id, patient_id=patient_row.id,
            seq_protocol_id=join_ids['seq_protocol'], tissue_pro_id=join_ids['tissue_pro'],
            data_pro_id=join_ids['data_pro']))
    return samples


def make_gene(db, name, gene_type='V', pseudo_gene=False):
    """A repertoire Gene row; pseudo_gene is seeded explicitly because apply_rep_filter_params
    filters on 'pseudo_gene == 0' whenever f_pseudo_genes is falsy, and a NULL column would silently
    drop every gene from the search."""

    return db.seed(Gene(name=name, type=gene_type, family='IGHV', species='Homo sapiens',
                        pseudo_gene=pseudo_gene))


def make_allele(db, gene_row, name, seq=TARGET, appears=1, novel=False, is_single_allele=True):
    """A repertoire Allele row; seq is explicit so candidates differ by construction, and pipeline_name
    defaults to '' rather than a fabricated primer translation this report never reads."""

    return db.seed(Allele(name=name, gene_id=gene_row.id, seq=seq, seq_len=str(len(seq)), appears=appears,
                          novel=novel, is_single_allele=is_single_allele, pipeline_name='', similar='',
                          low_confidence=False, max_kdiff=0))


def link_rep_allele(db, allele_row, sample_row):
    """Attach one allele measurement to a repertoire sample through AllelesSample."""

    db.seed(AllelesSample(allele_id=allele_row.id, sample_id=sample_row.id, patient_id=sample_row.patient_id,
                          hap='geno', kdiff=0.0, count=1, freq_by_clone=1.0, freq_by_seq=1.0, total_count=1))


def make_genomic_gene(db, name, gene_type='V', pseudo_gene=False):
    """A genomic Gene row; only name/type/family are non-nullable here. GenomicGene.pseudo_gene is the
    column apply_rep_filter_params filters wanted_genes on for this path too."""

    return db.seed(GenomicGene(name=name, type=gene_type, family='IGHV', pseudo_gene=pseudo_gene))


def make_genomic_sequence(db, gene_row, name, seq=TARGET, sequence_type='V-REGION', functional='Functional',
                          novel=False, appearances=1):
    """A genomic reference Sequence row. 'V-REGION' is one of the three suffixed types this report's
    IN list allows; the plain 'REGION' string used by the genotype assembly helper would not match."""

    return db.seed(GenomicSequence(name=name, imgt_name=name, gene_id=gene_row.id, sequence=seq,
                                   type=sequence_type, functional=functional, novel=novel,
                                   appearances=appearances))


def link_genomic_sequence(db, sample_row, sequence_row):
    """Attach a genomic reference sequence to a sample; the haplotype column stays NULL because this
    report never reads it."""

    db.seed(GenomicSampleSequence(sample_id=sample_row.id, sequence_id=sequence_row.id, haplotype=None))


class SequenceSearchFixture(unittest.TestCase):
    """Shared case fixture: per-case provider registry plus the call/report-read helpers.

    The report module binds app.vdjbase_dbs / app.genomic_dbs by name at import time, so the suite
    mutates those shared dicts during a case and restores them afterwards rather than patching one
    module's binding.
    """

    def setUp(self):
        self._databases = []
        self._original_vdjbase_dbs = dict(backend.vdjbase_dbs)
        self._original_genomic_dbs = dict(backend.genomic_dbs)

    def tearDown(self):
        for database in self._databases:
            database.close()
        backend.vdjbase_dbs.clear()
        backend.vdjbase_dbs.update(self._original_vdjbase_dbs)
        backend.genomic_dbs.clear()
        backend.genomic_dbs.update(self._original_genomic_dbs)

    def make_database(self, factory):
        """Create one provider and register its engine for disposal after the case."""

        database = factory()
        self._databases.append(database)
        return database

    def repertoire_dataset(self, locus='IGH'):
        """Register a repertoire provider under Human.<locus> for run() to look it up by."""

        database = self.make_database(RepertoireDatabase)
        backend.vdjbase_dbs.setdefault('Human', {})[locus] = database
        return database

    def genomic_dataset(self, locus='IGH'):
        """Register a genomic provider the same way."""

        database = self.make_database(GenomicDatabase)
        backend.genomic_dbs.setdefault('Human', {})[locus] = database
        return database

    def search_params(self, sequence=TARGET, ambiguous_alleles='Include', novel_alleles='Include', **overrides):
        """Parameters in the shape ReportsRunApi sends: the registry's three declared parameters plus
        the filter parameters every f_* consumer expects. apply_rep_filter_params rejects any missing
        f_gene_types/f_genes/f_pseudo_genes key with BadRequest (issue #93), which
        test_missing_filter_parameters_are_rejected_as_bad_request pins."""

        params = {'sequence': sequence, 'ambiguous_alleles': ambiguous_alleles,
                  'novel_alleles': novel_alleles, 'f_gene_types': [], 'f_genes': [],
                  'f_pseudo_genes': False}
        params.update(overrides)
        return params

    def search(self, rep_samples=None, genomic_samples=None, **overrides):
        """Run the registered report with html output and default parameters."""

        format = overrides.pop('format', 'html')
        result = sequence_search.run(format, 'Human', [], genomic_samples or [], [], rep_samples or [],
                                     self.search_params(**overrides))
        return result

    def artefact(self, result):
        """The report file send_report's url points at; the link is config plus a unique basename."""

        return os.path.join(backend.app.config['OUTPUT_PATH'], os.path.basename(result['url']))

    def html_doc(self, result):
        with open(self.artefact(result)) as fo:
            return fo.read()

    def csv_frame(self, result):
        """Read the xls report back as CSV with every field kept as the exact string written."""

        frame = pd.read_csv(self.artefact(result), dtype=str, keep_default_na=False)
        self.assertEqual(list(frame.columns), CSV_HEADER)
        return frame


# --------------------------------------------------------------------------- Registry ----------

class RegistryResolutionTests(unittest.TestCase):
    """Membership, declared formats/parameters and dispatch wiring, straight from reports.json."""

    def registry(self):
        with open(ROOT / 'api' / 'reports' / 'reports.json') as fo:
            return json.load(fo)['reports']

    def entry(self):
        reports = self.registry()
        self.assertIn('sequence_search', reports)
        return reports['sequence_search']

    def test_declared_formats_are_the_ones_the_report_implements(self):
        # The report rejects any format outside these two, so the catalogue and the implementation
        # must agree or a request name is silently unusable.
        self.assertEqual(self.entry()['format'], ['xls', 'html'])

    def test_declared_scope_and_filter_flags_match_the_registry_contract(self):
        entry = self.entry()
        self.assertEqual(entry['scope'], ['rep_sample', 'gen_sample'])
        # filter_params true means the runner adds f_* filter parameters to params before calling
        # run(); apply_rep_filter_params requires those keys, so this flag is load-bearing.
        self.assertTrue(entry['filter_params'])

    def test_declared_parameters_are_sequence_and_the_two_allele_selectors(self):
        params = {parameter['id']: parameter for parameter in self.entry()['params']}
        self.assertEqual(sorted(params), ['ambiguous_alleles', 'novel_alleles', 'sequence'])
        # sequence is a multiTextBox, so the declared widget carries no static option list.
        self.assertNotIn('options', params['sequence'])
        self.assertEqual(params['sequence']['type'], 'multiTextBox')
        for selector in ('ambiguous_alleles', 'novel_alleles'):
            self.assertEqual(params[selector]['type'], 'select')

    def test_declared_selector_options_are_the_ones_run_compares_for(self):
        params = {parameter['id']: parameter for parameter in self.entry()['params']}
        # run() only ever compares against 'Exclude', so an option list missing it would make the
        # selector unreachable while still being advertised to users.
        self.assertEqual(params['ambiguous_alleles']['options'], ['Exclude', 'Include'])
        self.assertEqual(params['novel_alleles']['options'], ['Include', 'Exclude'])

    def test_entry_carries_title_description_and_thumbnail(self):
        entry = self.entry()
        self.assertEqual(entry['title'], 'Search for Sequence Matches')
        self.assertEqual(entry['description'], 'Lists matches and near-matches to the specified sequence')
        self.assertEqual(entry['thumbnail'], 'sequence_search.png')

    def test_registered_name_resolves_to_the_real_report_module(self):
        module = importlib.import_module('api.reports.sequence_search')
        self.assertIs(module, sequence_search)

    def test_run_signature_matches_the_celery_dispatch_contract(self):
        # extensions.run_report imports api.reports.<name> and calls
        # runner.run(format, species, genomic_datasets, genomic_samples, rep_datasets, rep_samples, params).
        expected = [
            'format',
            'species',
            'genomic_datasets',
            'genomic_samples',
            'rep_datasets',
            'rep_samples',
            'params',
        ]
        self.assertEqual(list(inspect.signature(sequence_search.run).parameters), expected)


# ---------------------------------------------------------------------- Validation bounds -------

class SequenceSearchValidationTests(SequenceSearchFixture):
    """run() rejects unsupported formats and unusable sequences before touching a database."""

    def test_invalid_formats_are_rejected(self):
        # Registry-advertised 'xls' and 'html' are the only accepted values; case and empty strings
        # are not.
        self.repertoire_dataset()
        for bad_format in ('XLS', 'HTML', 'pdf', 'CSV', ''):
            with self.subTest(format=bad_format):
                with self.assertRaises(BadRequest) as ctx:
                    sequence_search.run(bad_format, 'Human', [], [], ['IGH'], [sample_dict()],
                                        self.search_params())
                self.assertEqual(ctx.exception.description, 'Invalid format requested')

    def test_missing_sequence_parameter_is_rejected(self):
        self.repertoire_dataset()
        params = self.search_params()
        params.pop('sequence')
        with self.assertRaises(BadRequest) as ctx:
            sequence_search.run('html', 'Human', [], [], ['IGH'], [sample_dict()], params)
        self.assertEqual(ctx.exception.description, 'Please specify a longer sequence to search for')

    def test_non_string_sequences_are_rejected(self):
        # Issue #93 item 4: the old guard only checked membership and length, so a list-valued
        # sequence (for example from a multiTextBox parameter) passed it and then crashed at
        # params['sequence'].lower() with an AttributeError; a non-string shorter value crashed
        # even earlier inside len(). A type check on the guard answers both as BadRequest, like
        # every other validation error in this report.
        self.repertoire_dataset()
        for bad_sequence in (['ACGTAC'] * 6, 12345):
            with self.subTest(sequence=bad_sequence):
                with self.assertRaises(BadRequest) as ctx:
                    sequence_search.run('html', 'Human', [], [], ['IGH'], [sample_dict()],
                                        self.search_params(sequence=bad_sequence))
                self.assertEqual(ctx.exception.description,
                                 'Please specify a longer sequence to search for')

    def test_missing_filter_parameters_are_rejected_as_bad_request(self):
        # Issue #93 item 3: apply_rep_filter_params indexed the three f_* keys directly, so a caller
        # that omitted one died with an unhandled KeyError instead of a report error. The helper now
        # raises BadRequest naming the missing key(s) before any query runs, for every report that
        # calls it; exercised here through the registered sequence-search report.
        self.repertoire_dataset()
        rep_samples = [sample_dict()]

        def description_without(*missing_keys):
            params = self.search_params()
            for key in missing_keys:
                params.pop(key)
            with self.assertRaises(BadRequest) as ctx:
                sequence_search.run('html', 'Human', [], [], ['IGH'], rep_samples, params)
            return ctx.exception.description

        self.assertEqual(description_without('f_gene_types'),
                         'Missing filter parameters: f_gene_types')
        self.assertEqual(description_without('f_genes'), 'Missing filter parameters: f_genes')
        self.assertEqual(description_without('f_pseudo_genes'),
                         'Missing filter parameters: f_pseudo_genes')
        self.assertEqual(
            description_without('f_gene_types', 'f_genes', 'f_pseudo_genes'),
            'Missing filter parameters: f_gene_types, f_genes, f_pseudo_genes')

    def test_short_sequences_are_rejected(self):
        # The bound is '<= 5' characters, so length 5 is the last rejected value and 6 the first
        # accepted one; both are pinned together because an off-by-one here silently searches
        # fragments instead of sequences.
        self.repertoire_dataset()
        for length in range(6):
            with self.subTest(length=length):
                with self.assertRaises(BadRequest) as ctx:
                    sequence_search.run('html', 'Human', [], [], ['IGH'], [sample_dict()],
                                        self.search_params(sequence='A' * length))
                self.assertEqual(ctx.exception.description, 'Please specify a longer sequence to search for')

    def test_length_six_sequence_is_accepted(self):
        # A six-character query is above the '<= 5' bound, so it runs rather than erroring. Its
        # threshold is 0.9 * 6 = 5.4, which every exact match clears and every single substitution
        # (5.0) does not — so this case pins both that a short query is searched at all and that the
        # same >= arithmetic applies at short lengths.
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        link_rep_allele(db, make_allele(db, make_gene(db, 'IGHV3-20'), 'IGHV3-20*99', seq='TTTTTT'), samples['S1'])

        mismatched = self.search(rep_samples=[sample_dict()], sequence='AAAAAA')
        self.assertEqual(mismatched['status'], 'ok')
        self.assertIn('No results found with >= 90% sequence identity.', self.html_doc(mismatched))

        matching_frame = self.csv_frame(self.search(rep_samples=[sample_dict()], sequence='TTTTTT', format='xls'))
        matching_rows = matching_frame.to_dict(orient='records')
        self.assertEqual(len(matching_rows), 1)
        self.assertEqual(float(matching_rows[0]['Score']), 6.0)
        # Stored sequences are compared case-insensitively, so the artifact echoes them lowercase.
        self.assertEqual(matching_rows[0]['Allele Sequence'], 'tttttt')

    def test_mixed_repertoire_chains_are_rejected(self):
        # Samples spanning two chains are an invalid request for a report that searches one chain;
        # the shared collate_samples helper raises it before any query runs.
        with self.assertRaises(BadRequest) as ctx:
            sequence_search.run('html', 'Human', [], [], ['IGH'],
                                [sample_dict(), sample_dict(name='S2', dataset='IGK')],
                                self.search_params())
        self.assertEqual(ctx.exception.description,
                         'This report requires all samples to be selected from the same chain (IGH, IGK, ...')

    def test_mixed_genomic_chains_are_rejected(self):
        # Both genomic sample dicts default to IGH, so naming the second one IGK is what makes this
        # a mixed request; collate_gen_samples raises before any provider lookup runs.
        with self.assertRaises(BadRequest) as ctx:
            sequence_search.run('html', 'Human', ['IGH'],
                                [genomic_sample_dict(), genomic_sample_dict(name='G2', dataset='IGK')],
                                [], [], self.search_params())
        self.assertEqual(ctx.exception.description,
                         'This report requires all samples to be selected from the same chain (IGH, IGK, ...')

    def test_no_samples_produces_an_empty_report_rather_than_an_error(self):
        # An empty selection is valid input: the loop bodies never execute and the report still
        # returns a well-formed empty result.
        result = self.search()
        doc = self.html_doc(result)
        self.assertEqual(result['status'], 'ok')
        self.assertIn('No results found with >= 90% sequence identity.', doc)
        frame = self.csv_frame(self.search(format='xls'))
        self.assertEqual(len(frame), 1)


# --------------------------------------------------------- Repertoire matching content ---------

class SequenceSearchRepertoireTests(SequenceSearchFixture):
    """Stored alleles are matched, filtered and scored against the query; output carries the source."""

    def seed_igh_dataset(self, db, sample_names=('S1',)):
        """IGHV3-20 carrying an exact-match allele at count 7; returns {sample_name: Sample}."""

        # The report reads 'appearances' from the Allele row itself, not from AllelesSample.count.
        samples = seed_repertoire_subject(db, list(sample_names))
        v320_gene = make_gene(db, 'IGHV3-20')
        exact_allele = make_allele(db, v320_gene, 'IGHV3-20*01', appears=7)
        for name in sample_names:
            link_rep_allele(db, exact_allele, samples[name])
        return samples

    def test_exact_match_is_reported_with_its_source(self):
        db = self.repertoire_dataset()
        self.seed_igh_dataset(db)
        result = self.search(rep_samples=[sample_dict(name='S1')])
        doc = self.html_doc(result)
        # The header names the search source: report type, dataset, allele label and its count.
        self.assertIn('AIRR-seq IGH IGHV3-20*01 (7 appearances)', doc)
        # format_alignment renders a Score line inside each block; 20.0 is exactly representable.
        self.assertIn('Score=20', doc)
        # The identity row proves real alignment rendering rather than a placeholder: every column
        # of the 20-character exact match pairs with itself.
        self.assertIn('|' * len(TARGET), doc)
        self.assertEqual(sorted(result.keys()), ['filename', 'status', 'url'])

    def test_uppercase_stored_sequences_are_matched(self):
        # Issue #37 regression: run() lowercases the query but read stored allele sequences verbatim,
        # so an uppercase candidate scored -4.8 against the lowercase target and was dropped from the
        # report even though the sequence was present. The fix mirrors the genomic path's .lower().
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        link_rep_allele(db, make_allele(db, make_gene(db, 'IGHV3-20'), 'IGHV3-20*01', seq=TARGET.upper(),
                                        appears=3), samples['S1'])

        doc = self.html_doc(self.search(rep_samples=[sample_dict()]))
        self.assertIn('AIRR-seq IGH IGHV3-20*01 (3 appearances)', doc)
        self.assertIn('Score=20', doc)

        # The displayed target is lowercased by the report, so an uppercase query is reflected back
        # normalized rather than echoed as typed.
        self.assertIn(TARGET.lower(), doc)

    def test_near_matches_pass_the_threshold_and_rank_below_exact_matches(self):
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        v320_gene = make_gene(db, 'IGHV3-20')
        link_rep_allele(db, make_allele(db, v320_gene, 'IGHV3-20*01', appears=7), samples['S1'])
        # One substitution scores 20 - 1.5 = 18.5, above the 18.0 threshold, so a near match is
        # reported; it must not displace the exact match, which scores higher.
        link_rep_allele(db, make_allele(db, v320_gene, 'IGHV3-20*99', seq=NEAR_MATCH, appears=1), samples['S1'])

        frame = self.csv_frame(self.search(rep_samples=[sample_dict()], format='xls'))
        rows = frame.to_dict(orient='records')
        scores = [float(row['Score']) for row in rows]
        self.assertEqual(sorted(scores, reverse=True), [20.0, 18.5])
        # Stable sort on equal scores keeps insertion order; here the values differ, so the top row
        # is pinned to the exact match.
        self.assertEqual(rows[0]['Allele'], 'IGHV3-20*01')
        self.assertEqual({row['Allele'] for row in rows}, {'IGHV3-20*01', 'IGHV3-20*99'})

    def test_candidates_below_the_threshold_are_not_reported(self):
        # A length-9 candidate aligns with end-gap penalties and scored 7.5 (float artifact aside)
        # against the 20-character query, so it is below threshold; membership rather than a raw
        # score is asserted because that value is not exactly representable as written.
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        v320_gene = make_gene(db, 'IGHV3-20')
        link_rep_allele(db, make_allele(db, v320_gene, 'IGHV3-20*99', seq=SHORT_PREFIX), samples['S1'])

        result = self.search(rep_samples=[sample_dict()])
        doc = self.html_doc(result)
        self.assertIn('No results found with >= 90% sequence identity.', doc)
        self.assertNotIn('IGHV3-20*99', doc)

    def test_score_equal_to_the_threshold_is_reported(self):
        # The >= comparison has to admit a score that equals the threshold, which no below- or
        # above-threshold case can show on its own: a strictly greater comparison would silently drop
        # this candidate. BOUNDARY_TARGET is 15 characters long, so the threshold is 13.5 and the
        # one-substitution candidate scores exactly that (both values are exactly representable).
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        v320_gene = make_gene(db, 'IGHV3-20')
        link_rep_allele(db, make_allele(db, v320_gene, 'IGHV3-20*99', seq=BOUNDARY_MATCH, appears=1), samples['S1'])

        rows = self.csv_frame(
            self.search(rep_samples=[sample_dict()], sequence=BOUNDARY_TARGET, format='xls'),
        ).to_dict(orient='records')
        self.assertEqual(len(rows), 1)
        # Score == threshold is the assertion that matters: it pins admission at the boundary rather
        # than mere presence in a report of matches.
        self.assertEqual(float(rows[0]['Score']), len(BOUNDARY_TARGET) * 0.9)
        self.assertEqual(rows[0]['Allele'], 'IGHV3-20*99')
        self.assertEqual(rows[0]['Target Sequence'], BOUNDARY_TARGET.lower())

    def test_two_substitution_candidate_is_below_threshold(self):
        # Two substitutions cap any alignment at L - 2*1 - 2*0.5 = 17 for this 20-character query,
        # below the 18.0 threshold regardless of which optimal alignment Biopython returns, so the
        # exclusion does not depend on tie-breaking between equal-scoring alignments.
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        v320_gene = make_gene(db, 'IGHV3-20')
        link_rep_allele(db, make_allele(db, v320_gene, 'IGHV3-20*98', seq=TWO_SUBSTITUTIONS), samples['S1'])

        result = self.search(rep_samples=[sample_dict()])
        self.assertIn('No results found with >= 90% sequence identity.', self.html_doc(result))

    def test_identical_sequences_from_different_alleles_share_one_result_block(self):
        # run() dedupes candidates by sequence string, so two different alleles carrying the same
        # sequence score once and report under one header; the spreadsheet still gets a row per
        # source dataset/allele because appearances are attributed separately.
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        v320_gene = make_gene(db, 'IGHV3-20')
        j4_gene = make_gene(db, 'IGHJ4')
        link_rep_allele(db, make_allele(db, v320_gene, 'IGHV3-20*01', appears=7), samples['S1'])
        link_rep_allele(db, make_allele(db, j4_gene, 'IGHJ4*02', seq=TARGET, appears=2), samples['S1'])

        doc = self.html_doc(self.search(rep_samples=[sample_dict()]))
        # One result block per distinct sequence, naming both sources joined by '; '.
        self.assertEqual(doc.count('Score=20'), 1)
        # One block covers both alleles, whose header lists each dataset separately.
        self.assertIn('IGHV3-20*01 (7 appearances); AIRR-seq IGH IGHJ4*02 (2 appearances)', doc)

        frame = self.csv_frame(self.search(rep_samples=[sample_dict()], format='xls'))
        rows = frame.to_dict(orient='records')
        self.assertEqual(sorted(row['Gene'] for row in rows), ['IGHJ4', 'IGHV3-20'])
        self.assertTrue(all(row['Allele Sequence'] == TARGET.lower() for row in rows))

    def test_deletion_and_or_allele_names_are_excluded(self):
        # The report filters both '%Del%' and '%OR%' out of allele names, so a matching sequence
        # stored under either label must not be searched. A control exact-match allele shows the
        # query still resolves normally.
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        v320_gene = make_gene(db, 'IGHV3-20')
        link_rep_allele(db, make_allele(db, v320_gene, 'IGHV3-20*01', appears=7), samples['S1'])
        # Names that collide with the two excluded patterns.
        deleted = make_allele(db, v320_gene, 'IGHD3*Del', seq=TARGET)
        delimited = make_allele(db, make_gene(db, 'IGHM'), 'IGHM*OR', seq=TARGET)
        for allele_row in (deleted, delimited):
            link_rep_allele(db, allele_row, samples['S1'])

        doc = self.html_doc(self.search(rep_samples=[sample_dict()]))
        self.assertIn('IGHV3-20*01 (7 appearances)', doc)
        self.assertNotIn('IGHD3*Del', doc)
        self.assertNotIn('IGHM*OR', doc)

    def test_novel_allele_selector_excludes_novel_rows(self):
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        v320_gene = make_gene(db, 'IGHV3-20')
        novel_allele = make_allele(db, v320_gene, 'IGHJ4*NOV', seq=NEAR_MATCH, novel=True)
        link_rep_allele(db, novel_allele, samples['S1'])

        default_doc = self.html_doc(self.search(rep_samples=[sample_dict()]))
        self.assertIn('Score=18.5', default_doc)  # 'Include' is the advertised default

        excluded_doc = self.html_doc(self.search(rep_samples=[sample_dict()], novel_alleles='Exclude'))
        self.assertIn('No results found with >= 90% sequence identity.', excluded_doc)
        self.assertNotIn('IGHJ4*NOV', excluded_doc)

    def test_ambiguous_allele_selector_excludes_non_single_allele_rows(self):
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        v320_gene = make_gene(db, 'IGHV3-20')
        ambiguous = make_allele(db, v320_gene, 'IGHV3-20X*01', seq=NEAR_MATCH, is_single_allele=False)
        link_rep_allele(db, ambiguous, samples['S1'])

        default_doc = self.html_doc(self.search(rep_samples=[sample_dict()]))
        self.assertIn('IGHV3-20X*01 (1 appearances)', default_doc)

        excluded_doc = self.html_doc(self.search(rep_samples=[sample_dict()], ambiguous_alleles='Exclude'))
        self.assertNotIn('IGHV3-20X*01', excluded_doc)

    def test_gene_name_filter_restricts_the_search(self):
        # f_genes lists the genes the user selected; a matching allele outside that list is not
        # searched at all, which matters because a filter that silently widened would report
        # sequences the requester never asked about.
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        v320_gene = make_gene(db, 'IGHV3-20')
        j4_gene = make_gene(db, 'IGHJ4')
        link_rep_allele(db, make_allele(db, v320_gene, 'IGHV3-20*01', appears=7), samples['S1'])
        link_rep_allele(db, make_allele(db, j4_gene, 'IGHJ4*02', seq=TARGET, appears=2), samples['S1'])

        unfiltered = self.search(rep_samples=[sample_dict()])
        self.assertIn('IGHV3-20*01 (7 appearances); AIRR-seq IGH IGHJ4*02 (2 appearances)',
                      self.html_doc(unfiltered))

        filtered = self.search(rep_samples=[sample_dict()], f_genes=['IGHV3-20'])
        doc = self.html_doc(filtered)
        self.assertIn('IGHV3-20*01 (7 appearances)', doc)
        self.assertNotIn('IGHJ4', doc)  # the whole IGHJ4 allele is outside the requested gene list

    def test_gene_type_filter_restricts_the_search(self):
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        link_rep_allele(db, make_allele(db, make_gene(db, 'IGHV3-20'), 'IGHV3-20*01', appears=7), samples['S1'])
        # A constant-region allele carrying the same sequence is only reachable if type filtering is
        # ignored, so its absence pins f_gene_types behaviour.
        link_rep_allele(db, make_allele(db, make_gene(db, 'IGHM', gene_type='C'), 'IGHM*01', seq=TARGET), samples['S1'])

        doc = self.html_doc(self.search(rep_samples=[sample_dict()], f_gene_types=['V']))
        self.assertIn('IGHV3-20*01 (7 appearances)', doc)
        self.assertNotIn('IGHM*01', doc)

    def test_pseudo_genes_are_excluded_only_when_the_filter_is_off(self):
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        pseudo_gene = make_gene(db, 'IGHD5-18', pseudo_gene=True)
        link_rep_allele(db, make_allele(db, pseudo_gene, 'IGHD5-18*01', seq=NEAR_MATCH), samples['S1'])

        off_doc = self.html_doc(self.search(rep_samples=[sample_dict()]))
        self.assertIn('No results found with >= 90% sequence identity.', off_doc)  # f_pseudo_genes falsy

        on_doc = self.html_doc(self.search(rep_samples=[sample_dict()], f_pseudo_genes=True))
        self.assertIn('IGHD5-18*01 (1 appearances)', on_doc)


# ------------------------------------------------------------- Genomic matching content --------

class SequenceSearchGenomicTests(SequenceSearchFixture):
    """The genomic path applies its own type, novelty and functional filters to sample-linked rows."""

    def seed_igh_genomic_dataset(self, db):
        """IGHV3-20 exact match plus a novel J allele; returns {sample_name: GenomicSample}."""

        samples = seed_genomic_subject(db, ['G1'])
        v320_gene = make_genomic_gene(db, 'IGHV3-20')
        j4_gene = make_genomic_gene(db, 'IGHJ4')
        link_genomic_sequence(db, samples['G1'],
                              make_genomic_sequence(db, v320_gene, 'IGHV3-20*01', appearances=7))
        link_genomic_sequence(db, samples['G1'],
                              make_genomic_sequence(db, j4_gene, 'IGHJ4*NOV', seq=NEAR_MATCH, novel=True))
        return samples

    def test_genomic_exact_and_near_matches_are_reported(self):
        db = self.genomic_dataset()
        self.seed_igh_genomic_dataset(db)
        rows = self.csv_frame(
            self.search(genomic_samples=GENOMIC_SAMPLES, format='xls'),
        ).to_dict(orient='records')
        scores = sorted((float(row['Score']) for row in rows), reverse=True)
        self.assertEqual(scores, [20.0, 18.5])
        # The genomic path labels its rows 'Genomic' rather than the repertoire type; that difference
        # is the only thing telling a reader which source produced a row.
        self.assertEqual({row['Type'] for row in rows}, {'Genomic'})
        self.assertEqual({row['Allele'] for row in rows}, {'IGHV3-20*01', 'IGHJ4*NOV'})

    def test_genomic_source_labels_reach_the_html_header(self):
        db = self.genomic_dataset()
        self.seed_igh_genomic_dataset(db)
        doc = self.html_doc(self.search(genomic_samples=GENOMIC_SAMPLES))
        self.assertIn('Genomic IGH IGHV3-20*01 (7 appearances)', doc)
        self.assertIn('|' * len(TARGET), doc)

    def test_genomic_novel_selector_excludes_novel_rows(self):
        db = self.genomic_dataset()
        self.seed_igh_genomic_dataset(db)

        included_rows = self.csv_frame(
            self.search(genomic_samples=GENOMIC_SAMPLES, format='xls')).to_dict(orient='records')
        self.assertEqual({row['Allele'] for row in included_rows}, {'IGHV3-20*01', 'IGHJ4*NOV'})

        excluded_rows = self.csv_frame(self.search(
            genomic_samples=GENOMIC_SAMPLES, format='xls', novel_alleles='Exclude')).to_dict(orient='records')
        self.assertEqual({row['Allele'] for row in excluded_rows}, {'IGHV3-20*01'})

    def test_non_region_sequence_types_are_not_searched(self):
        # The genomic query filters on an IN list of the three suffixed region types, so a sequence
        # stored without that suffix is never a candidate — unlike the '%REGION%' filter used by the
        # genotype assembly path, which would have matched it.
        db = self.genomic_dataset()
        samples = seed_genomic_subject(db, ['G1'])
        v320_gene = make_genomic_gene(db, 'IGHV3-20')
        link_genomic_sequence(db, samples['G1'],
                              make_genomic_sequence(db, v320_gene, 'IGHV3-20*01', appearances=7))
        link_genomic_sequence(db, samples['G1'],
                              make_genomic_sequence(db, v320_gene, 'IGHK*99', seq=TARGET, sequence_type='CDR'))

        frame = self.csv_frame(self.search(genomic_samples=GENOMIC_SAMPLES, format='xls'))
        self.assertEqual({row['Allele'] for row in frame.to_dict(orient='records')}, {'IGHV3-20*01'})

    def test_functional_filter_applies_only_when_pseudo_genes_are_excluded(self):
        db = self.genomic_dataset()
        samples = seed_genomic_subject(db, ['G1'])
        v320_gene = make_genomic_gene(db, 'IGHV3-20')
        link_genomic_sequence(db, samples['G1'],
                              make_genomic_sequence(db, v320_gene, 'IGHV3-20*01', appearances=7))
        link_genomic_sequence(db, samples['G1'], make_genomic_sequence(
            db, v320_gene, 'IGHD5-18*01', seq=NEAR_MATCH, sequence_type='D-REGION', functional='Pseudo'))

        filtered_frame = self.csv_frame(self.search(genomic_samples=GENOMIC_SAMPLES, format='xls'))
        self.assertEqual({row['Allele'] for row in filtered_frame.to_dict(orient='records')}, {'IGHV3-20*01'})

        unfiltered_frame = self.csv_frame(self.search(
            genomic_samples=GENOMIC_SAMPLES, format='xls', f_pseudo_genes=True))
        self.assertEqual({row['Allele'] for row in unfiltered_frame.to_dict(orient='records')},
                         {'IGHV3-20*01', 'IGHD5-18*01'})

    def test_ambiguous_allele_selector_has_no_effect_on_the_genomic_path(self):
        # Pinned as reference behaviour, not approved: the selector maps to Allele.is_single_allele on
        # the repertoire path only, and GenomicSequence has no equivalent column, so on a genomic-only
        # request it is advertised by reports.json but does nothing. Recorded here so the gap is known
        # rather than discovered; issue #93 reviewed it and took no action (no column or filter added,
        # declared parameters unchanged), so this pin stands until that decision is revisited.
        db = self.genomic_dataset()
        samples = seed_genomic_subject(db, ['G1'])
        v320_gene = make_genomic_gene(db, 'IGHV3-20')
        link_genomic_sequence(db, samples['G1'],
                              make_genomic_sequence(db, v320_gene, 'IGHV3-20*01', appearances=7))

        default_rows = self.csv_frame(
            self.search(genomic_samples=GENOMIC_SAMPLES, format='xls')).to_dict(orient='records')
        excluded_rows = self.csv_frame(self.search(
            genomic_samples=GENOMIC_SAMPLES, format='xls', ambiguous_alleles='Exclude')).to_dict(orient='records')
        self.assertEqual(default_rows, excluded_rows)  # every row and field, not just the first one

    def test_dataset_routing_follows_the_sample_dicts_not_the_dataset_argument(self):
        # run() ignores genomic_datasets; the provider is looked up by the dataset each sample dict
        # names, so passing a different value there cannot redirect the search.
        db = self.genomic_dataset(locus='IGK')
        samples = seed_genomic_subject(db, ['G1'])
        link_genomic_sequence(db, samples['G1'], make_genomic_sequence(
            db, make_genomic_gene(db, 'IGHV3-20'), 'IGHV3-20*01'))

        frame = self.csv_frame(self.search(
            genomic_samples=[genomic_sample_dict(dataset='IGK', name='G1')], format='xls'))
        self.assertEqual(frame.to_dict(orient='records')[0]['Dataset'], 'IGK')


# ------------------------------------------------------------------- Spreadsheet and HTML -------

class SequenceSearchOutputTests(SequenceSearchFixture):
    """The artefacts themselves: real spreadsheet rows, well-formed HTML, matching attachment names."""

    def seed_exact_match(self, db, sample_name='S1', allele_name='IGHV3-20*01'):
        samples = seed_repertoire_subject(db, [sample_name])
        link_rep_allele(db, make_allele(db, make_gene(db, 'IGHV3-20'), allele_name, appears=7), samples[sample_name])

    def test_attachment_names_match_the_bytes_written(self):
        # Issue #94: the attachment name has to describe the artefact's content, not the format the
        # caller asked for. A hardcoded '.csv' once named an HTML report a spreadsheet; naming the
        # CSV-written 'xls' branch '.xls' is the same defect on the other side. The maintainer chose
        # to name that artefact '.csv' and leave the CSV writer alone, which is what the sibling CSV
        # reports already do (allele_support, novel_samples, novel_haplotypes all return '.csv').
        db = self.repertoire_dataset()
        self.seed_exact_match(db)
        rep_samples = [sample_dict()]

        params = self.search_params()
        html_result = sequence_search.run(
            'html', 'Human', [], [], ['IGH'], rep_samples, params)
        xls_result = sequence_search.run(
            'xls', 'Human', [], [], ['IGH'], rep_samples, params)

        self.assertEqual(html_result['filename'], 'sequence_search.html')
        self.assertEqual(xls_result['filename'], 'sequence_search.csv')
        self.assertEqual((html_result['status'], xls_result['status']), ('ok', 'ok'))
        for result in (html_result, xls_result):
            # The url is the configured link plus the report basename, so the file send_report points
            # at exists on disk under OUTPUT_PATH.
            self.assertTrue(result['url'].endswith(os.path.basename(self.artefact(result))))

        # A name is only honest if the bytes carry it: the 'xls' artefact opens as comma-separated
        # text under the declared CSV header rather than as a workbook, and the HTML artefact as a
        # document. Asserting both keeps the pairing a contract instead of a coincidence.
        with open(self.artefact(xls_result)) as fo:
            self.assertEqual(fo.readline().strip(), ','.join(CSV_HEADER))
        with open(self.artefact(html_result)) as fo:
            self.assertTrue(fo.read().startswith('<html>'))

    def test_spreadsheet_carries_real_row_content(self):
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        v320_gene = make_gene(db, 'IGHV3-20')
        link_rep_allele(db, make_allele(db, v320_gene, 'IGHV3-20*01', seq=TARGET, appears=7), samples['S1'])
        # A dotted stored sequence is compared after dot removal, so a pipeline artifact of gaps in the
        # middle of an allele does not make it look absent.
        dotted = make_allele(db, v320_gene, 'IGHV3-20*99', seq='.'.join(TARGET), appears=1)
        link_rep_allele(db, dotted, samples['S1'])

        frame = self.csv_frame(self.search(rep_samples=[sample_dict()], format='xls'))
        rows = frame.to_dict(orient='records')
        by_allele = {row['Allele']: row for row in rows}

        expected_row = {
            'Score': '20.0',
            'Dataset': 'IGH',
            'Type': 'AIRR-seq',
            'Gene': 'IGHV3-20',
            'Allele': 'IGHV3-20*01',
            'Appearances': '7',
            'Allele Sequence': TARGET.lower(),
            'Target Sequence': TARGET.lower(),
        }
        self.assertEqual(by_allele['IGHV3-20*01'], expected_row)
        # Dots are stripped from the stored sequence too, so this candidate matches exactly.
        self.assertEqual(by_allele['IGHV3-20*99']['Score'], '20.0')
        self.assertEqual(len(rows), 2)

    def test_empty_spreadsheet_has_a_placeholder_row_with_the_target(self):
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        link_rep_allele(db, make_allele(db, make_gene(db, 'IGHV3-20'), 'IGHV3-20*99', seq=SHORT_PREFIX), samples['S1'])

        frame = self.csv_frame(self.search(rep_samples=[sample_dict()], format='xls'))
        row = frame.to_dict(orient='records')[0]
        # The header is what a reader sees, so the empty report still carries every declared column
        # plus the query that produced no matches.
        self.assertEqual(sorted(row), sorted(CSV_HEADER))
        self.assertEqual({key: value for key, value in row.items() if key != 'Target Sequence'},
                         {key: '' for key in CSV_HEADER if key != 'Target Sequence'})
        self.assertEqual(row['Target Sequence'], TARGET.lower())

    def test_html_report_is_well_formed_and_shows_the_query(self):
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        v320_gene = make_gene(db, 'IGHV3-20')
        link_rep_allele(db, make_allele(db, v320_gene, 'IGHV3-20*01', seq=TARGET), samples['S1'])

        doc = self.html_doc(self.search(rep_samples=[sample_dict()]))
        self.assertTrue(doc.startswith('<html>'))
        self.assertTrue(doc.endswith('</html>'))
        # The query is echoed back as one preformatted block; newlines are removed so a pasted
        # multi-line sequence does not break the page.
        self.assertIn('Target sequence: <pre><code>', doc)
        self.assertIn(TARGET.lower(), doc)
        self.assertNotIn('\r', doc)

    def test_multiline_query_is_normalised_before_scoring_and_display(self):
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        link_rep_allele(db, make_allele(db, make_gene(db, 'IGHV3-20'), 'IGHV3-20*01', seq=TARGET), samples['S1'])

        query = '\n'.join(TARGET[i:i + 5] for i in range(0, len(TARGET), 5))
        doc = self.html_doc(self.search(rep_samples=[sample_dict()], sequence=query))
        # Scoring strips newlines from the query; display also strips carriage returns, so neither
        # leaks into the page. The block is still scored against the same 20-character target.
        self.assertIn('Score=20', doc)
        rendered = doc.split('Target sequence: <pre><code>')[1].split('</code>')[0]
        self.assertEqual(rendered.replace('\n', ''), TARGET.lower())


if __name__ == '__main__':
    unittest.main()
