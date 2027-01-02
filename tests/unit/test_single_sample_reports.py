"""Registered single-sample genotype and haplotype report contracts.

Issue #36 (python-314-regression-buildout, ticket 9): prove that both registered single-sample
reports in the active report catalogue produce the scientific content they are meant to, by
exercising run() directly against in-memory databases built from synthetic rows through the real
models — real genotype assembly and primer translation, no mocked computation output. Every
expectation below is derived by hand from the stated synthetic dataset; classifications, membership,
counts, k-diffs and file names are compared exactly because every value on these paths is a string
or an integer rendered as one — no floating-point tolerance can matter here.

api/reports/reports.json, not a duplicated name list, decides which reports are in scope
(tests/unit/test_report_scope.py covers that registry mechanics). This module resolves the two
single-sample entries against the live catalogue and exercises them: RegistryResolutionTests pins
membership, declared formats/parameters and the dispatch signature before any behaviour is asserted,
so a report added to or dropped from reports.json cannot drift past this suite silently. The
unregistered legacy implementations stay out of scope per tests/README.md.

Rendering boundary: HTML output is produced by R scripts (html_multiple_genotype_hoverText.R /
Haplotype_plot.R) invoked through api.reports.reports.run_rscript as an external binary, and PDF
additionally needs wkhtmltopdf/Xelatex in the deployment image. Neither exists here, so run_rscript
is mocked at that boundary: FakeRscript records the exact script name and command line, writes a
placeholder artifact where -o points (keeping the non-empty-output success check real), and returns
True. Everything downstream of the binary — output files, TSV content, gene order files, gene
translation, send_report — runs for real. Genuine R-script rendering remains unverified in unit
tests and is recorded as a required integration scenario: both formats must be exercised on a
deployed stack with the runtime and required services of issues #45/#47 before release approval,
rather than mocked away and silently marked done here.

Hand-derived repertoire dataset ('IGH', sample S1):

    IGHV3-20*01  -> allele label '01' (the '*' branch strips the gene prefix), count 7,
                   freq_by_clone 3, freq_by_seq 1, k_diff 0.0, total 21. A second Allele row
                   ('IGHV3-20X*01') collides on that label within the same gene — AllelesSample's
                   (allele_id, patient_id, sample_id) primary key forbids duplicate measurement
                   rows per allele-sample pair, so this is the only way a duplicate label occurs.
                   Assembly must keep the first measurement and print "seen multiply" rather than
                   merge, overwrite or add either one. Frequencies are seeded as whole numbers
                   because freq_by_clone/freq_by_seq are Integer columns in production too — decimal
                   seeds would silently truncate there, so they cannot pin what the deployed stack
                   stores.
    IGHJ4*NOVEL  -> 'NOVEL', count 3, freq_by_clone 1, freq_by_seq 0, k_diff 0.5, total 9
    Genes carry explicit locus_order/alpha_order so both order-file branches are deterministic:
    alpha puts IGHJ4 before IGHV3-20, locus puts IGHV3-20 first.

Hand-derived genomic dataset ('IGH', sample G1; run() forces the chain to the dataset name):

    IGHV3-20*01  REGION/Functional -> '01'
    IGHJ4*NOVEL  REGION/Functional -> 'NOVEL'
    IGHD5-18*01  REGION but Pseudo  -> excluded by functional=True on the genomic path
    IGHK*99      CDR type           -> excluded by the '%REGION%' filter

Hand-derived haplotype dataset ('IGH', sample S1, haplo_gene IGHD3-3):

    Gene/allele rows:
        IGHV6-1 gene, allele IGHV6-1*99 with pipeline_name 'IGHV5-1*02'
        IGHD3   gene, allele IGHD3*Del  with pipeline_name 'IGHD3*Del'

    find_primer_translations maps each comma-separated pipeline token to the VDJbase allele name:
    trans gains 'IGHV5-1*02' -> 'IGHV6-1*99' and 'IGHD3*Del' -> 'IGHD3*Del'. Gene substitution only
    fires when the token's gene prefix differs from the VDJbase one, so gene_subs gains exactly
    {'IGHV5-1': 'IGHV6-1'} (prefix, then suffixes joined with '/').

    Sample haplotype file (columns gene, clone, pipe_A, pipe_B, kdiff — columns at positions 2-4 are
    the ones run() translates):

        IGHD3   a  Del     none-here  7
        IGHV5-1 b  02      -          99

    translate_primer_alleles looks up gene + '*' + cell: 'IGHD3*Del' hits and returns the VDJbase
    allele's suffix — identity here because both names carry Del; 'IGHV5-1*02' hits too, but the
    VDJbase name says *99, so this row visibly shows a real mapping substitution rather than an echo.
    Unmatched cells ('none-here', '-', '7', '99') pass through unchanged, and kdiff sits in position 4
    where it is also translated yet matches no token, pinning the pass-through behaviour there. The
    gene column is then substituted separately: 'IGHV5-1' -> 'IGHV6-1'; 'IGHD3' stays because
    substitution keys must match exactly and only the pipeline prefix differs from the gene name.

Two findings surfaced while deriving these cases; both are crashes rather than contracts (the fixes
are part of this ticket):

  1. rep_single_haplotype.run() indexed the one_or_none() haplotype-file lookup unguarded, so a sample
     with no HaplotypesFile row for the requested haplo_gene answered TypeError('NoneType' object is
     not subscriptable) — an opaque traceback through extensions.run_report's generic handler instead
     of the clean BadRequest its sibling "recorded file missing on disk" case uses. The two
     unresolvable-gene tests pin the fixed behaviour: a None check before indexing raises a BadRequest
     naming sample and haplotyping gene, in keeping with every other missing-data case here.

  2. That lookup also filtered on HaplotypesFile.by_gene_s, a hybrid whose SQL expression is
     substr(by_gene, 4) while its Python property is by_gene[4:] — and neither ever equals haplo_gene
     for stored rows, because nothing in this codebase writes prefixed values into by_gene
     (process_haplotype stores the bare gene name). The report's gene lookup could therefore never
     match a real dataset: every request crashed on finding 1 once it reached the filter. Fixed by
     comparing by_gene directly, exactly as haplo_heatmap.py does for the same parameter; the hybrid's
     own expression is left untouched because changing its meaning would silently alter API output
     elsewhere that consumes it.

Ordering: the assembly queries carry no ORDER BY, so row order is insertion order in practice;
content assertions sort rows or read them into dicts first so nothing depends on it. The order-file
tests pin the full deterministic sequence because those queries do carry an explicit ORDER BY. The
haplotype TSV that run() reads is rewritten by check_tab_file (index=True, index_label=False), whose
extra column pandas reads back as the implicit index without shifting the data columns — verified by
round-trip; assertions about positions 2-4 rely on that alignment holding.

No tolerances are used anywhere: every value in these reports is a string or an integer rendered as
one, so all assertions on those values are exact comparisons — which is what the acceptance criteria
require before approving any case as a gate. The one exception is k_diff, a DECIMAL column that this
suite's in-memory sqlite engine cannot round-trip losslessly (the dialect converts through floats and
the value arrives distorted); its rendered 10-decimal representation on the deployed stack belongs to
the integration scenarios recorded above rather than to these unit assertions.
"""

import importlib
import inspect
import json
import os
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd
from sqlalchemy import create_engine
from sqlalchemy.orm import sessionmaker
from werkzeug.exceptions import BadRequest

ROOT = Path(__file__).resolve().parents[2]

from tests.support import load_app  # noqa: E402

backend = load_app()

from api.reports import rep_single_genotype, rep_single_haplotype  # noqa: E402
from api.vdjbase.vdjbase import VDJBASE_SAMPLE_PATH  # noqa: E402
from db.genomic_airr_model import DataPro as GenomicDataPro  # noqa: E402
from db.genomic_airr_model import Patient as GenomicPatient, SeqProtocol as GenomicSeqProtocol  # noqa: E402
from db.genomic_airr_model import Sample as GenomicSample, Study as GenomicStudy  # noqa: E402
from db.genomic_airr_model import TissuePro as GenomicTissuePro  # noqa: E402
from db.genomic_db import Base as GenomicBase  # noqa: E402
from db.genomic_db import Gene as GenomicGene, SampleSequence as GenomicSampleSequence  # noqa: E402
from db.genomic_db import Sequence as GenomicSequence  # noqa: E402
from db.vdjbase_airr_model import DataPro, Patient, Sample, SeqProtocol, Study, TissuePro  # noqa: E402
from db.vdjbase_model import Allele, AllelesSample, Base, Gene, HaplotypesFile, SamplesHaplotype  # noqa: E402


def sample_dict(name='S1', dataset='IGH'):
    """A sample dict exactly as ReportsRunApi hands one to the runner.

    The repertoire path reads pcr_target_locus off it (the genomic path sets that itself), so every
    caller-provided dict must carry it — run() would otherwise KeyError, not fail cleanly."""

    return {'sample_name': name, 'dataset': dataset, 'pcr_target_locus': dataset}


class InMemoryDatabase:
    """Stand-in for the deployed content provider each report's run() consumes.

    One engine per instance owns a private in-memory SQLite database created from the shared model
    metadata; get_session() hands out sessions bound to it, matching the ContentProvider contract.
    Rows are seeded through one long-lived session so committed objects stay readable afterwards.
    """

    def __init__(self, base):
        self.engine = create_engine('sqlite://')
        base.metadata.create_all(self.engine)
        self._session_factory = sessionmaker(bind=self.engine)
        # One long-lived seeding session keeps committed objects readable afterwards.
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
        # three join rows are shared. geno_detection is optional and unread by the reports.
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
    return {name: db.seed(GenomicSample(sample_name=name, study_id=study_row.id, patient_id=patient_row.id,
                                        seq_protocol_id=join_ids['seq_protocol'], tissue_pro_id=join_ids['tissue_pro'],
                                        data_pro_id=join_ids['data_pro'])) for name in sample_names}


def make_gene(db, name, locus_order=None, alpha_order=None):
    """A repertoire Gene row; type/family/species are non-nullable in the model."""

    return db.seed(Gene(name=name, type='V', family='IGHV', species='Homo sapiens', pseudo_gene=False,
                        locus_order=locus_order, alpha_order=alpha_order))


def make_allele(db, gene_row, name, pipeline_name=''):
    """A repertoire Allele row; pipeline_name is the source of primer translations and is NOT NULL,
    so 'no pipeline entry' is the empty string."""

    return db.seed(Allele(name=name, pipeline_name=pipeline_name, seq_len='106', similar='', appears=1,
                          gene_id=gene_row.id, is_single_allele=True, low_confidence=False, novel=False,
                          seq='ATCG', max_kdiff=0))


def link_rep_allele(db, allele_row, sample_row, count=10, freq_by_clone=2.5, freq_by_seq=1.25,
                    kdiff=0.0, total_count=50):
    """Attach one allele measurement to a repertoire sample through AllelesSample."""

    db.seed(AllelesSample(allele_id=allele_row.id, sample_id=sample_row.id, patient_id=sample_row.patient_id,
                          hap='geno', kdiff=kdiff, count=count, freq_by_clone=freq_by_clone,
                          freq_by_seq=freq_by_seq, total_count=total_count))


def make_genomic_gene(db, name, locus_order=None, alpha_order=None):
    """A genomic Gene row; only name/type/family are non-nullable here."""

    return db.seed(GenomicGene(name=name, type='V', family='IGHV', locus_order=locus_order,
                               alpha_order=alpha_order))


def make_genomic_sequence(db, gene_row, name, functional='Functional', sequence_type='REGION'):
    """A genomic reference Sequence row; '%REGION%' is what the assembly query filters on."""

    return db.seed(GenomicSequence(name=name, imgt_name=name, type=sequence_type, functional=functional,
                                   novel=False, sequence='ATCG', gene_id=gene_row.id))


def link_genomic_sequence(db, sample_row, sequence_row):
    """Attach a genomic reference sequence to a sample; the haplotype column stays NULL because
    fully_haplotyped=False on this report path leaves it unread."""

    db.seed(GenomicSampleSequence(sample_id=sample_row.id, sequence_id=sequence_row.id, haplotype=None))


def seed_haplotypes_file(db, sample_row, by_gene, file_name=None):
    """Wire a HaplotypesFile row for one sample through SamplesHaplotype; by_gene stores the bare
    haplotype gene name ('IGHD3-3') exactly as process_haplotype writes it — nothing in this codebase
    prefixes it, so comparisons are against the full name. The recorded file name defaults to one
    derived from the sample, matching write_sample_haplotype_file's layout, so a test can never be
    polluted by a leftover file written under another sample's name."""

    if file_name is None:
        file_name = 'samples/%s_hap.tsv' % sample_row.sample_name
    hap_file = db.seed(HaplotypesFile(by_gene=by_gene, allele_col1='', allele_col2='', file=file_name))
    return db.seed(SamplesHaplotype(samples_id=sample_row.id, haplotypes_file_id=hap_file.id))


def write_sample_haplotype_file(species, dataset, sample_name, rows):
    """Create a real pipeline haplotype file where rep_single_haplotype expects to find it.

    STATIC_PATH points at this suite's temporary directory in unit mode, so the on-disk read, the
    check_tab_file rewrite and the column translations all run against real files rather than mocks.
    rows is [(header tuple), (data row tuples)...] written as TSV.
    """

    path = os.path.join(VDJBASE_SAMPLE_PATH, species, dataset)
    os.makedirs(path, exist_ok=True)
    sample_path = os.path.join(path, '%s_hap.tsv' % sample_name)
    header, *data_rows = rows
    with open(sample_path, 'w', newline='') as fo:
        fo.write('\t'.join(header) + '\n')
        for row in data_rows:
            fo.write('\t'.join(str(value) for value in row) + '\n')
    return sample_path


def read_tsv(path):
    """Read a report-written TSV back with every field kept as the exact string written, so the
    empty 'note' column stays an empty string instead of becoming NaN."""

    return pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)


def rows_by_gene(frame):
    """A {gene: row} mapping; allele joins carry no ORDER BY, so nothing depends on row order."""

    return {row.gene: row for row in frame.sort_values('gene').itertuples(index=False)}


class FakeRscript:
    """Records run_rscript invocations and stands in for the external R rendering binary.

    The report family invokes it as run_rscript(script_name, command_line); the fake keeps the
    script name and the exact argv — including the -o output path, which must exist and be non-empty
    for the success branch to continue — and returns True so the rest of run() proceeds unchanged.
    """

    def __init__(self, write_output=True):
        self.write_output = write_output
        self.calls = []

    def __call__(self, script, args, cwd=None):
        self.calls.append((script, list(args)))
        if self.write_output:
            output_path = args[args.index('-o') + 1]
            with open(output_path, 'w') as fo:
                fo.write('rendered report placeholder\n')
        return True


class SingleSampleReportFixture(unittest.TestCase):
    """Shared case fixture: per-case provider registry and an optional FakeRscript.

    The report modules bind app.vdjbase_dbs / app.genomic_dbs by name at import time, so the suite
    mutates those shared dicts during a case and restores them afterwards rather than patching one
    module's binding (a replaced binding would not reach get_order_file's copy of the name).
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

    def make_database(self, factory):
        """Create one provider and register its engine for disposal after the case."""

        database = factory()
        self._databases.append(database)
        return database

    def rscript(self, module=rep_single_genotype, write_output=True):
        """Install a FakeRscript on a report module's run_rscript binding and return it."""

        fake = FakeRscript(write_output=write_output)
        patcher = patch.object(module, 'run_rscript', fake)
        patcher.start()
        self.addCleanup(patcher.stop)
        return fake

    def rscript_args(self, rscript):
        """The exact command line run() handed the R binary on its last invocation."""

        return rscript.calls[-1][1]

    def output_path(self, rscript, flag='-o'):
        """The artifact path recorded for flag's value; also the report file when -o is used."""

        args = self.rscript_args(rscript)
        return args[args.index(flag) + 1]


# --------------------------------------------------------------------------- Registry ----------

class RegistryResolutionTests(unittest.TestCase):
    """Membership, declared formats/parameters and dispatch wiring, straight from reports.json."""

    def registry(self):
        with open(ROOT / 'api' / 'reports' / 'reports.json') as fo:
            return json.load(fo)['reports']

    def test_both_reports_are_registered_with_pdf_and_html_formats(self):
        reports = self.registry()
        for name in ('rep_single_genotype', 'rep_single_haplotype'):
            self.assertIn(name, reports)
            self.assertEqual(reports[name]['format'], ['pdf', 'html'])

    def test_report_parameters_come_from_the_registry(self):
        reports = self.registry()
        genotype_params = reports['rep_single_genotype']['params']
        haplotype_params = reports['rep_single_haplotype']['params']
        # A single sample needs no extra parameter; the haplotype report is driven by haplo_gene.
        self.assertEqual(genotype_params, [])
        self.assertEqual([p['id'] for p in haplotype_params], ['haplo_gene'])
        self.assertEqual(haplotype_params[0]['type'], 'textBox')

    def test_registered_names_resolve_to_real_report_modules(self):
        self.assertIs(importlib.import_module('api.reports.rep_single_genotype'), rep_single_genotype)
        self.assertIs(importlib.import_module('api.reports.rep_single_haplotype'), rep_single_haplotype)

    def test_run_signatures_match_the_celery_dispatch_contract(self):
        # extensions.run_report imports api.reports.<name> and calls
        # runner.run(format, species, genomic_datasets, genomic_samples, rep_datasets, rep_samples, params) —
        # the names and positional order must not drift.
        expected = ['format', 'species', 'genomic_datasets', 'genomic_samples', 'rep_datasets',
                    'rep_samples', 'params']
        for module in (rep_single_genotype, rep_single_haplotype):
            self.assertEqual(list(inspect.signature(module.run).parameters), expected)


# ---------------------------------------------------------------------- Validation bounds -------

class SingleGenotypeValidationTests(SingleSampleReportFixture):
    """run() rejects wrong cardinality, formats, missing data and unsupported chains before any R."""

    def test_zero_samples_are_rejected(self):
        self.repertoire_dataset()
        with self.assertRaises(BadRequest) as ctx:
            rep_single_genotype.run('html', 'Human', None, [], [], [], {})
        self.assertEqual(ctx.exception.description, 'This report processes a single genotype')

    def test_two_repertoire_samples_are_rejected(self):
        self.repertoire_dataset()
        with self.assertRaises(BadRequest) as ctx:
            rep_single_genotype.run('html', 'Human', None, [], ['IGH'],
                                    [sample_dict(), sample_dict(name='S2')], {})
        self.assertEqual(ctx.exception.description, 'This report processes a single genotype')

    def test_mixed_repertoire_and_genomic_samples_are_rejected(self):
        self.repertoire_dataset()
        with self.assertRaises(BadRequest) as ctx:
            rep_single_genotype.run('html', 'Human', None, [sample_dict(name='G1')], ['IGH'],
                                    [sample_dict()], {})
        self.assertEqual(ctx.exception.description, 'This report processes a single genotype')

    def test_invalid_formats_are_rejected(self):
        for bad_format in ('xls', 'PDF', ''):
            with self.subTest(format=bad_format):
                with self.assertRaises(BadRequest) as ctx:
                    rep_single_genotype.run(bad_format, 'Human', None, [], ['IGH'], [sample_dict()], {})
                self.assertEqual(ctx.exception.description, 'Invalid format requested')

    def test_repertoire_sample_without_allele_links_is_rejected(self):
        db = self.repertoire_dataset()
        seed_repertoire_subject(db, ['S1'])  # the sample exists but carries no allele measurements
        with self.assertRaises(BadRequest) as ctx:
            rep_single_genotype.run('html', 'Human', None, [], ['IGH'], [sample_dict()], {})
        self.assertEqual(ctx.exception.description, 'Genotype data for sample IGH/S1 is not available')

    def test_genomic_sample_without_sequences_is_rejected(self):
        db = self.genomic_dataset()
        seed_genomic_subject(db, ['G1'])
        with self.assertRaises(BadRequest) as ctx:
            rep_single_genotype.run('html', 'Human', 'IGH', [{'sample_name': 'G1', 'dataset': 'IGH'}],
                                    None, [], {})
        self.assertEqual(ctx.exception.description, 'Genotype data for sample IGH/G1 is not available')

    def test_ighc_dataset_without_genotype_hits_missing_data_first(self):
        # Order pin: the empty-genotype check runs before the chain check, so an unsupported dataset
        # with no data reports missing data, not the chain rejection.
        db = self.repertoire_dataset(locus='IGHC')
        seed_repertoire_subject(db, ['S1'])
        with self.assertRaises(BadRequest) as ctx:
            rep_single_genotype.run('html', 'Human', None, [], ['IGHC'], [sample_dict(dataset='IGHC')], {})
        self.assertEqual(ctx.exception.description, 'Genotype data for sample IGHC/S1 is not available')

    def test_ighc_dataset_with_genotype_is_rejected(self):
        db = self.repertoire_dataset(locus='IGHC')
        samples = seed_repertoire_subject(db, ['S1'])
        link_rep_allele(db, make_allele(db, make_gene(db, 'IGHG1'), 'IGHG1*01'), samples['S1'])
        with self.assertRaises(BadRequest) as ctx:
            rep_single_genotype.run('html', 'Human', None, [], ['IGHC'], [sample_dict(dataset='IGHC')], {})
        self.assertEqual(ctx.exception.description, 'Sorry, genotype report is not available for IGHC samples')


# ----------------------------------------------------------------------- Genotype content --------

class SingleGenotypeContentTests(SingleSampleReportFixture):
    """run() assembles real genotype rows and hands them to R; TSV, order file and response pinned."""

    def seed_igh_dataset(self, db):
        """Repertoire rows from the module docstring; returns {sample_name: Sample}."""

        samples = seed_repertoire_subject(db, ['S1'])
        v320_gene = make_gene(db, 'IGHV3-20', locus_order=1, alpha_order=3)
        j4_gene = make_gene(db, 'IGHJ4', locus_order=3, alpha_order=2)
        v320_allele = make_allele(db, v320_gene, 'IGHV3-20*01')
        j4_allele = make_allele(db, j4_gene, 'IGHJ4*NOVEL')
        link_rep_allele(db, v320_allele, samples['S1'], count=7, freq_by_clone=3, freq_by_seq=1,
                        kdiff=0.0, total_count=21)
        # A second Allele row whose label collides with the first ('IGHV3-20X*01' -> '01'): assembly
        # must keep the first measurement and print only — see test_colliding_allele_label_keeps_first.
        link_rep_allele(db, make_allele(db, v320_gene, 'IGHV3-20X*01'), samples['S1'], count=99,
                        freq_by_clone=99, kdiff=5.0, total_count=99)
        link_rep_allele(db, j4_allele, samples['S1'], count=3, freq_by_clone=1, freq_by_seq=0,
                        kdiff=0.5, total_count=9)
        return samples

    def test_repertoire_genotype_tsv_has_hand_derived_content(self):
        db = self.repertoire_dataset()
        self.seed_igh_dataset(db)
        rscript = self.rscript()
        rep_single_genotype.run('html', 'Human', None, [], ['IGH'], [sample_dict()], {})

        frame = read_tsv(self.output_path(rscript, '-i'))
        self.assertEqual(list(frame.columns), ['subject', 'gene', 'alleles', 'counts', 'total', 'note',
                                               'kh', 'kd', 'kt', 'kq', 'k_diff', 'GENOTYPED_ALLELES',
                                               'Freq_by_Clone', 'Freq_by_Seq', 'genotyped_alleles',
                                               'freq_by_clone', 'freq_by_seq'])
        rows = rows_by_gene(frame)
        self.assertEqual(sorted(rows), ['IGHJ4', 'IGHV3-20'])

        v320, j4 = rows['IGHV3-20'], rows['IGHJ4']
        # The subject is the sample name itself; fake_genotype stamps it on every row. k_diff is
        # seeded but not asserted here — see the module docstring's decimal-rendering boundary.
        self.assertEqual(v320.subject, 'S1')
        self.assertEqual(j4.subject, 'S1')
        self.assertEqual((v320.alleles, v320.counts, v320.total), ('01', '7', '21'))
        self.assertEqual((v320.note, v320.kh, v320.kd, v320.kt, v320.kq), ('', '1', '1', '1', '1'))
        self.assertEqual((v320.GENOTYPED_ALLELES, v320.genotyped_alleles), ('01', '01'))
        self.assertEqual((v320.Freq_by_Clone, v320.freq_by_clone, v320.Freq_by_Seq, v320.freq_by_seq),
                         ('3', '3', '1', '1'))

        self.assertEqual((j4.alleles, j4.counts, j4.total), ('NOVEL', '3', '9'))
        self.assertEqual((j4.Freq_by_Clone, j4.freq_by_clone, j4.Freq_by_Seq, j4.freq_by_seq),
                         ('1', '1', '0', '0'))

    def test_colliding_allele_label_keeps_first_measurement(self):
        # Dedupe contract made explicit: two Allele rows in one gene whose labels collide (the only
        # duplicate path the primary keys allow) contribute nothing but a log line — not a count,
        # not a k_diff, not a frequency. Assembly keeps the first measurement it sees.
        db = self.repertoire_dataset()
        self.seed_igh_dataset(db)  # seeds both IGHV3-20*01 and the colliding IGHV3-20X*01
        rscript = self.rscript()
        rep_single_genotype.run('html', 'Human', None, [], ['IGH'], [sample_dict()], {})

        frame = read_tsv(self.output_path(rscript, '-i'))
        rows = rows_by_gene(frame)
        self.assertEqual(sorted(rows), ['IGHJ4', 'IGHV3-20'])  # no third row: collision merged away
        v320 = rows['IGHV3-20']
        self.assertEqual((v320.alleles, v320.counts, v320.total, v320.freq_by_clone),
                         ('01', '7', '21', '3'))  # first measurement, not the colliding one

    def test_genomic_genotype_tsv_applies_functional_and_region_filters(self):
        db = self.genomic_dataset()
        samples = seed_genomic_subject(db, ['G1'])
        v320_gene = make_genomic_gene(db, 'IGHV3-20', locus_order=1, alpha_order=3)
        j4_gene = make_genomic_gene(db, 'IGHJ4', locus_order=3, alpha_order=2)
        d518_gene = make_genomic_gene(db, 'IGHD5-18', locus_order=2, alpha_order=1)
        k_gene = make_genomic_gene(db, 'IGHK', locus_order=0, alpha_order=0)
        link_genomic_sequence(db, samples['G1'], make_genomic_sequence(db, v320_gene, 'IGHV3-20*01'))
        link_genomic_sequence(db, samples['G1'], make_genomic_sequence(db, j4_gene, 'IGHJ4*NOVEL'))
        # Pseudo (non-functional) sequence: the genomic path requests functional=True, so it drops out.
        link_genomic_sequence(db, samples['G1'], make_genomic_sequence(db, d518_gene, 'IGHD5-18*01',
                                                                       functional='Pseudo'))
        # Non-REGION sequence type: excluded by the assembly query's '%REGION%' filter.
        link_genomic_sequence(db, samples['G1'], make_genomic_sequence(db, k_gene, 'IGHK*99',
                                                                       sequence_type='CDR'))

        rscript = self.rscript()
        rep_single_genotype.run('html', 'Human', ['IGH'], [{'sample_name': 'G1', 'dataset': 'IGH'}],
                                None, [], {})

        rows = rows_by_gene(read_tsv(self.output_path(rscript, '-i')))
        self.assertEqual(sorted(rows), ['IGHJ4', 'IGHV3-20'])  # only the two filtered-in genes survive
        self.assertEqual({gene: row.alleles for gene, row in rows.items()},
                         {'IGHJ4': 'NOVEL', 'IGHV3-20': '01'})
        # Each surviving link contributes exactly one read; genomic assembly stamps k_diff as the max.
        self.assertTrue(all(row.counts == '1' and row.total == '1' and row.k_diff == '1000'
                            for row in rows.values()))

    def test_rscript_command_carries_report_inputs(self):
        db = self.repertoire_dataset()
        self.seed_igh_dataset(db)
        rscript = self.rscript()
        rep_single_genotype.run('html', 'Human', None, [], ['IGH'], [sample_dict()], {})

        script, args = rscript.calls[-1]
        self.assertEqual(script, rep_single_genotype.MULTIPLE_GENOTYPE_SCRIPT)
        self.assertEqual(args[args.index('-t') + 1], 'T')       # html renders as HTML
        self.assertEqual(args[args.index('--samp') + 1], 'S1')
        self.assertEqual(args[args.index('-c') + 1], 'IGH')     # chain comes from pcr_target_locus
        order_file = args[args.index('-g') + 1]
        self.assertTrue(order_file.endswith('Human_IGH_alpha_order.tsv'))
        with open(order_file) as fo:
            self.assertEqual(fo.read().split('\n'), ['IGHJ4', 'IGHV3-20'])  # default: alpha order

    def test_locus_order_parameter_switches_the_order_file(self):
        db = self.repertoire_dataset()
        self.seed_igh_dataset(db)
        rscript = self.rscript()
        rep_single_genotype.run('html', 'Human', None, [], ['IGH'], [sample_dict()], {'sort_order': 'Locus'})

        args = self.rscript_args(rscript)
        order_file = args[args.index('-g') + 1]
        self.assertTrue(order_file.endswith('Human_IGH_locus_order.tsv'))
        with open(order_file) as fo:
            self.assertEqual(fo.read().split('\n'), ['IGHV3-20', 'IGHJ4'])

    def test_send_report_contract_for_html_and_pdf(self):
        db = self.repertoire_dataset()
        self.seed_igh_dataset(db)
        rscript = self.rscript()

        html_result = rep_single_genotype.run('html', 'Human', None, [], ['IGH'], [sample_dict()], {})
        report_path_html = self.output_path(rscript)
        self.assertEqual(html_result, {'status': 'ok', 'filename': None,
                                       'url': backend.app.config['OUTPUT_REPORT_LINK'] + os.path.basename(report_path_html)})

        pdf_result = rep_single_genotype.run('pdf', 'Human', None, [], ['IGH'], [sample_dict()], {})
        report_path_pdf = self.output_path(rscript)
        self.assertEqual(pdf_result['status'], 'ok')
        self.assertEqual(pdf_result['filename'], 'Human_IGH_S1_genotype.pdf')
        self.assertTrue(pdf_result['url'].endswith(os.path.basename(report_path_pdf)))

    def test_rscript_returning_empty_output_is_a_bad_request(self):
        db = self.repertoire_dataset()
        self.seed_igh_dataset(db)
        self.rscript(write_output=False)  # the binary claims success but writes nothing
        with self.assertRaises(BadRequest) as ctx:
            rep_single_genotype.run('html', 'Human', None, [], ['IGH'], [sample_dict()], {})
        self.assertEqual(ctx.exception.description, 'No output from report')


# -------------------------------------------------------------------------- Haplotype bounds -----

class SingleHaplotypeValidationTests(SingleSampleReportFixture):
    """run() rejects wrong cardinality, formats, unresolvable and missing haplotype files."""

    def test_zero_repertoire_samples_are_rejected(self):
        self.repertoire_dataset()
        with self.assertRaises(BadRequest) as ctx:
            rep_single_haplotype.run('html', 'Human', None, [], ['IGH'], [], {'haplo_gene': 'IGHD3-3'})
        self.assertEqual(ctx.exception.description, 'This report processes a single repertoire-derived haplotype')

    def test_two_repertoire_samples_are_rejected(self):
        self.repertoire_dataset()
        with self.assertRaises(BadRequest) as ctx:
            rep_single_haplotype.run('html', 'Human', None, [], ['IGH'],
                                     [sample_dict(), sample_dict(name='S2')], {'haplo_gene': 'IGHD3-3'})
        self.assertEqual(ctx.exception.description, 'This report processes a single repertoire-derived haplotype')

    def test_invalid_formats_are_rejected(self):
        for bad_format in ('xls', 'PDF'):
            with self.subTest(format=bad_format):
                with self.assertRaises(BadRequest) as ctx:
                    rep_single_haplotype.run(bad_format, 'Human', None, [], ['IGH'], [sample_dict()],
                                             {'haplo_gene': 'IGHD3-3'})
                self.assertEqual(ctx.exception.description, 'Invalid format requested')

    def test_unlinked_sample_is_a_clean_bad_request(self):
        # Issue #36 finding: with no HaplotypesFile row for the sample+gene this used to raise
        # TypeError from p[0] on a None lookup, surfacing as an opaque traceback in report status.
        db = self.repertoire_dataset()
        seed_repertoire_subject(db, ['S1'])  # the sample exists but carries no haplotype file row
        rscript = self.rscript(module=rep_single_haplotype)  # must never be reached
        with self.assertRaises(BadRequest) as ctx:
            rep_single_haplotype.run('html', 'Human', None, [], ['IGH'], [sample_dict()],
                                     {'haplo_gene': 'IGHD3-3'})
        self.assertEqual(ctx.exception.description,
                         'No haplotype file recorded for sample IGH/S1 with haplotyping gene IGHD3-3')
        self.assertEqual(rscript.calls, [])

    def test_wrong_haplo_gene_is_a_clean_bad_request(self):
        # The haplo_gene parameter drives the lookup: a different gene must find nothing rather than
        # silently borrowing whatever file happens to be recorded.
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S1'])
        seed_haplotypes_file(db, samples['S1'], 'IGHD5-1')
        rscript = self.rscript(module=rep_single_haplotype)
        with self.assertRaises(BadRequest) as ctx:
            rep_single_haplotype.run('html', 'Human', None, [], ['IGH'], [sample_dict()],
                                     {'haplo_gene': 'IGHD3-3'})
        self.assertEqual(ctx.exception.description,
                         'No haplotype file recorded for sample IGH/S1 with haplotyping gene IGHD3-3')
        self.assertEqual(rscript.calls, [])

    def test_recorded_file_missing_on_disk_is_rejected(self):
        # A distinct sample name keeps this case immune to the haplotype-file leftover a content
        # test leaves behind in the shared STATIC_PATH temp dir: it is the only case here that
        # reaches the on-disk check, and its expectation depends on that file being absent.
        db = self.repertoire_dataset()
        samples = seed_repertoire_subject(db, ['S9'])
        seed_haplotypes_file(db, samples['S9'], 'IGHD3-3')  # no file written
        rscript = self.rscript(module=rep_single_haplotype)
        with self.assertRaises(BadRequest) as ctx:
            rep_single_haplotype.run('html', 'Human', None, [], ['IGH'], [sample_dict(name='S9')],
                                     {'haplo_gene': 'IGHD3-3'})
        self.assertEqual(ctx.exception.description, 'Genotype file for sample IGH/S9 is missing')
        self.assertEqual(rscript.calls, [])


# -------------------------------------------------------------------------- Haplotype content -----

class SingleHaplotypeContentTests(SingleSampleReportFixture):
    """run() resolves the haplotype file, translates pipeline names and hands off to R."""

    def seed_dataset(self, db):
        """Gene/allele rows from the module docstring; returns {sample_name: Sample}."""

        samples = seed_repertoire_subject(db, ['S1'])
        make_allele(db, make_gene(db, 'IGHV6-1', locus_order=1, alpha_order=3),
                    'IGHV6-1*99', pipeline_name='IGHV5-1*02')
        make_allele(db, make_gene(db, 'IGHD3', locus_order=2, alpha_order=2),
                    'IGHD3*Del', pipeline_name='IGHD3*Del')
        seed_haplotypes_file(db, samples['S1'], 'IGHD3-3')
        return samples

    def haplotype_rows(self):
        """The docstring's sample file: two rows, five columns, positions 2-4 translated."""

        return [('gene', 'clone', 'pipe_A', 'pipe_B', 'kdiff'),
                ('IGHD3', 'a', 'Del', 'none-here', 7),
                ('IGHV5-1', 'b', '02', '-', 99)]

    def test_translated_haplotype_tsv_has_hand_derived_content(self):
        db = self.repertoire_dataset()
        self.seed_dataset(db)
        write_sample_haplotype_file('Human', 'IGH', 'S1', self.haplotype_rows())
        rscript = self.rscript(module=rep_single_haplotype)
        params = {'haplo_gene': 'IGHD3-3'}
        rep_single_haplotype.run('html', 'Human', None, [], ['IGH'], [sample_dict()], params)

        script, args = rscript.calls[-1]
        self.assertEqual(script, rep_single_haplotype.PERSONAL_HAPLOTYPE_SCRIPT)
        self.assertEqual(args[args.index('-t') + 1], 'T')       # html renders as HTML
        self.assertEqual(args[args.index('--samp') + 1], 'S1')
        self.assertEqual(args[args.index('-c') + 1], 'IGH')     # chain comes from pcr_target_locus
        order_file = args[args.index('-g') + 1]
        self.assertTrue(order_file.endswith('Human_IGH_alpha_order.tsv'))

        rows = rows_by_gene(read_tsv(self.output_path(rscript, '-i')))
        self.assertEqual(sorted(rows), ['IGHD3', 'IGHV6-1'])

        # Row 1: gene IGHD3 has no substitution entry and stays; its Del allele hits the translation
        # table and echoes back unchanged.
        igd3 = rows['IGHD3']
        self.assertEqual((igd3.clone, igd3.pipe_A, igd3.pipe_B, igd3.kdiff), ('a', 'Del', 'none-here', '7'))

        # Row 2: gene substituted IGHV5-1 -> IGHV6-1; pipe_A '02' hits the table and comes back as
        # the VDJbase allele's suffix '99' — a real mapping substitution, not an echo. Unmatched cells
        # pass through, and kdiff matches no token anywhere.
        ighv6 = rows['IGHV6-1']
        self.assertEqual((ighv6.clone, ighv6.pipe_A, ighv6.pipe_B, ighv6.kdiff), ('b', '99', '-', '99'))

    def test_send_report_contract_for_html_and_pdf(self):
        db = self.repertoire_dataset()
        self.seed_dataset(db)
        write_sample_haplotype_file('Human', 'IGH', 'S1', self.haplotype_rows())
        rscript = self.rscript(module=rep_single_haplotype)
        params = {'haplo_gene': 'IGHD3-3'}

        html_result = rep_single_haplotype.run('html', 'Human', None, [], ['IGH'], [sample_dict()], params)
        report_path_html = self.output_path(rscript)
        self.assertEqual(html_result, {'status': 'ok', 'filename': None,
                                       'url': backend.app.config['OUTPUT_REPORT_LINK'] + os.path.basename(report_path_html)})

        pdf_result = rep_single_haplotype.run('pdf', 'Human', None, [], ['IGH'], [sample_dict()], params)
        report_path_pdf = self.output_path(rscript)
        self.assertEqual(pdf_result['status'], 'ok')
        self.assertEqual(pdf_result['filename'], 'Human_IGH_S1_IGHD3-3_haplotype.pdf')
        self.assertTrue(pdf_result['url'].endswith(os.path.basename(report_path_pdf)))

    def test_short_haplo_gene_name_sent_by_the_ui_finds_the_file(self):
        db = self.repertoire_dataset()
        self.seed_dataset(db)
        write_sample_haplotype_file('Human', 'IGH', 'S1', self.haplotype_rows())
        rscript = self.rscript(module=rep_single_haplotype)
        rep_single_haplotype.run('html', 'Human', None, [], ['IGH'], [sample_dict()], {'haplo_gene': 'D3-3'})
        self.assertEqual(len(rscript.calls), 1)

    def test_locus_order_parameter_switches_the_order_file(self):
        db = self.repertoire_dataset()
        self.seed_dataset(db)  # IGHV6-1 locus 1 / alpha 3; IGHD3 locus 2 / alpha 2
        write_sample_haplotype_file('Human', 'IGH', 'S1', self.haplotype_rows())
        rscript = self.rscript(module=rep_single_haplotype)
        params = {'haplo_gene': 'IGHD3-3', 'sort_order': 'Locus'}
        rep_single_haplotype.run('html', 'Human', None, [], ['IGH'], [sample_dict()], params)

        args = self.rscript_args(rscript)
        order_file = args[args.index('-g') + 1]
        self.assertTrue(order_file.endswith('Human_IGH_locus_order.tsv'))
        with open(order_file) as fo:
            self.assertEqual(fo.read().split('\n'), ['IGHV6-1', 'IGHD3'])


if __name__ == '__main__':
    unittest.main()
