"""Build-time verification for the repertoire database pipeline (issue #34).

Ticket 7 of python-314-regression-buildout: identify which builder paths the dependency-upgrade work
touches, and prove with disposable databases built from synthetic filesystem inputs that they still
select the right records and commit the right state — never touching a production database. All
databases below are SQLite files under a per-test temporary directory; every build runs in its own
working directory so cwd-relative stage writes stay contained.

Affected paths, all exercised end to end by this module:

    db/vdjbase_maint.py::create_single_database -- the entry point make_vdjbase_db.py drives. It
        creates the schema before any stage runs, records each stage name through
        job.update_state(state='PENDING', ...), and stops at the first exception while keeping
        whatever earlier stages already committed.
    db/vdjbase_reference.py -- gene_order.py loading, IMGT-style reference FASTA parsing with
        duplicate-sequence merging into '.similar', alias-set intake.
    db/vdjbase_projects.py (+ db/vdjbase_airr_common.py schema CSV) -- projects.yml / MiAIRR
        metadata intake and the per-sample commit of Study/Patient/Sample plus the shared
        TissuePro/SeqProtocol/DataPro/GenoDetection rows.
    db/vdjbase_genotypes.py -- TIGER genotype parsing, allele audit log, undeletable-sample
        handling, haplotype filename ingestion (new_alleles is a module global and is snapshotted
        and restored around every build so tests stay order-independent).
    db/vdjbase_cross_sample.py -- appearance counts, per-family gene frequencies, patterns.
    db/vdjbase_confidence.py -- novel checks and the novels.fasta write-out.
    db/source_details.py -- git provenance via a subprocess.

External scientific execution: none is required to verify build-time behaviour. The only subprocess
in the whole chain is `git log` inside source_details, which degrades gracefully (provenance stays
None) outside a checkout; db/vdjbase_igsnper.py drives external programs through Popen but is
report-time only and is not imported by any builder module. There is therefore no mocked-executable
gap to paper over here — real pipeline execution with external programs belongs in a separate
integration ticket, and nothing below fakes one.

Approved synthetic dataset (one build per test; expectations hand-derived from the source):

    reference/gene_order.py     4 genes in LOCUS_ORDER; ALPHA_ORDER deliberately omits IGHJ4 to
                                exercise the fallback ordering counter; PSEUDO_GENES=[IGHD3-3]
    reference/IGH_genes.fasta   IGHV3-20*01 and *02 share one sequence, so dedup merges *02 into
                                *01's .similar and no row is created for either *02 or *03; plus
                                IGHD3-3*01, IGHD3-9*01, IGHJ4*01 -- one Allele per distinct sequence
    reference/alias_set_1/      alias set whose sequence matches the IGHV record -> alias_1 column
    reference/alias_set_empty/  no FASTA inside, so it must not create an allele_aliases row
    samples/P/P_S1_S2/          tigger_geno.tsv (5 rows incl. a repeat call) and a haplotype file;
                                new-style layout keyed by the full sample name 'P_S1_S2'
    projects.yml                study P / subject S1 / samples P_S1_S2 + P_S1_S3; S3 has no genotype file

Quirks pinned at reference behaviour (none of them is a contract this suite may invent around):

  1. A declared sample with no genotype file on disk is deleted from the sample table, but its Study
     and Patient rows survive and the deletion message lands in the result list.
  2. Genotyping re-calls the same allele for the same sample: add2sample de-duplicates on
     (allele, sample, hap='geno'), so no second AllelesSample row appears — but the call's own name
     is still appended to Allele.pipeline_name and to allele_audit_log.csv, and a dropped repeat
     call never reaches stored max_kdiff either.
  3. extract_files appends the formatted directory name to its local result list but raises with
     the '%s' placeholder still unformatted; only in_situ=False (unzipped upload) paths can hit it.
  4. Haplotype filenames without '-' yield an empty gene prefix, so allele_col1/2 look like
     '_IGHJ4*01'.
  5. add_alias_sets logs 'Processing alias set N' after incrementing, so the first (and only)
     populated alias set is reported as number 2.
"""

import csv
import json
import os
import shutil
import tempfile
import unittest
import zipfile
from copy import deepcopy
from datetime import datetime
from types import SimpleNamespace
from unittest.mock import patch

from sqlalchemy import create_engine
from sqlalchemy.orm import sessionmaker

from tests.support import load_app

# `load_app()` patches the test configuration and imports app, so it has to run before the application
# modules below (same reason as tests/unit/test_refbook_results.py). The builder modules do not need
# a Flask app themselves, but this suite follows the established pattern so nothing can pull in an
# unpatched configuration transitively.
backend = load_app()

import db.vdjbase_genotypes as genotypes_module  # noqa: E402 -- module-global new_alleles must be isolated per build
import db.vdjbase_projects as projects_module    # noqa: E402 -- module-global compound_genes likewise

# One import per source module, as PEP 8 expects; the two model modules are split across lines only
# because their full name lists do not fit on one.
from db.vdjbase_airr_model import DataPro, GenoDetection, Patient, Sample, SeqProtocol, Study, TissuePro  # noqa: E402
from db.vdjbase_maint import create_single_database  # noqa: E402
from db.vdjbase_model import (  # noqa: E402
    Allele, AlleleAliasSets, AllelesPattern, AllelesSample, Base, Details, Gene, GenesDistribution,
    HaplotypesFile, SamplesHaplotype)


# --------------------------------------------------------------------------- synthetic dataset ---

IGHV_SEQUENCE = 'CAGTGCAGTGGCCGTCTCCAAGCGCCAGCACCAACTCGAAGTTGCTTTCGTGCCGTGA'
IGHD3_SEQUENCE = 'ATCATGCTCAGTTTGTTCTCATTTTTTTGTAAATTTTA'
IGHD9_SEQUENCE = 'GTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCG'
IGHJ4_SEQUENCE = 'CCTGCCCTCACAGGGAGCCCAGCAACGGCTCCCTGGA'
HAPLOTYPE_FILENAME = 'P_S1_S2_gene-IGHJ4.01_IGHJ4.02_haplotype.tsv'

# The three section objects (Genotype Detections / Sequence Protocol / Tissue Processing) are indexed by
# their own 'Name' value up front, so a project.yml that omits any one of them aborts the studies stage
# even when nothing references it -- pinned in RepertoireBuildFailures below. Non-dotted YML attributes
# are read straight off the project mapping, so all five study-level ones must be present or the studies
# stage dies on a missing key before it can commit anything. The 'Samples' keys are full sample names:
# the YML-only fallback path rebuilds study/patient/sample from '_' split segments in commit_database,
# so short keys like 'S2' never work there. Section records use the schema CSV's YML attribute names
# ('Sub Cell Type', 'Alignment Tool') as their keys.
PROJECTS_YML = """\
P_S1:
  Accession id: PRJ-SYNTH-001
  Contact: lab-contact@example.org
  Institute: Synthetic Immunology Institute
  Researcher: Dr Synth
  Reference: doi.example/synthetic-igh-study
  Number of Subjects: 2
  Number of Samples: 2
  Genotype Detections:
    geno-main:
      Name: geno-main
      Alignment Tool: blast
  Sequence Protocol: {}
  Tissue Processing:
    tissue-main:
      Name: tissue-main
      Sub Cell Type: naive
  Samples:
    P_S1_S2:
      Genotype Detection Name: geno-main
      Tissue Processing Name: tissue-main
    P_S1_S3:
      Genotype Detection Name: geno-main
      Tissue Processing Name: tissue-main
"""

GENE_ORDER_PY = """\
LOCUS_ORDER = ['IGHV3-20', 'IGHD3-3', 'IGHD3-9', 'IGHJ4']
ALPHA_ORDER = ['IGHV3-20', 'IGHD3-3', 'IGHD3-9']  # IGHJ4 deliberately absent: exercises the fallback counter
PSEUDO_GENES = ['IGHD3-3']
"""

TIGER_HEADER = ['gene', 'GENOTYPED_ALLELES', 'k_diff', 'counts', 'alleles', 'Freq_by_Clone', 'Freq_by_Seq']
TIGER_ROWS = [
    # One row per gene. process_tigger_genotype prefixes the gene column onto whatever these fields
    # contain, so they carry bare allele numbers; a single-digit number gets a leading zero. The
    # 'alleles' column drives count lookups, so its entries must match the same bare form ('Del'
    # markers are excluded from counts by the del check).
    ['IGHV3-20', '01', '0.5', '42,7,93', '01,02,03', '1', '1'],
    ['IGHD3-3', '01', '1.25', '7,68', '01,Del', '1', '6'],
    ['IGHD3-9', '01', '0.3', '25,17', '01,Del', '1', '1'],
    ['IGHJ4', '01', '0.8', '19,11', '01,Del', '1', '19'],
    # Second call to the same V allele. No new AllelesSample row (dedup below), but its own name is
    # appended to Allele.pipeline_name and recorded in the audit log under *02, which never becomes
    # a row of its own because it shares a sequence with *01. The third 'alleles' entry sits past
    # the counts list on purpose so the index guard keeps it out of allele_counts.
    ['IGHV3-20', '02', '0.6', '15,27', '01,03,02', '0', '2'],
]

EXPECTED_STAGES = [
    'Importing reference alleles',
    'Importing studies',
    'Processing deleted alleles',
    'Processing genotypes',
    'Processing alias sets',
    'Processing haplotypes',
    'Analyzing allele appearances',
    'Calculating gene frequencies',
    'Calculating patterns',
    'Creating confidence reports',
]

EXPECTED_HAPPY_RESULT = [
    'Reference alleles added',
    'Processing metadata',
    'Adding deleted alleles',
    'Processing genotype files',
    # S3 is declared in projects.yml but has no genotype file on disk: the sample row is dropped
    # and this message is the only trace of the decision.
    'Error: no genotype file for sample P_S1_S3 - removing from sample list',
    # Quirk 5: add_alias_sets logs after incrementing, so the first populated alias set reports as 2.
    'Processing alias set 2',
    'Alias sets processed',
    'Processing haplotype files',
    'Updating allele appearance counts',
    'Updating overall gene frequencies',
    'Calculating patterns',
    'Running confidence checks',
]

# Per-allele expectations for the four non-delivery alleles ('*Del' markers are asserted separately).
# Frequencies below are per gene within its family, not per sample totals: IGHD3-3 and IGHD3-9 share
# family 'IGHD', so 6/7 and 1/7 only make sense after both D genes are summed together.
EXPECTED_ALLELES = {
    # Quirk 2: the repeat *02 call left no AllelesSample row, so stored max_kdiff stays at the first
    # call's 0.5 even though pipeline_name and the audit log remember the second one.
    'IGHV3-20*01': {'gene': 'IGHV3-20', 'seq': IGHV_SEQUENCE, 'similar': '|IGHV3-20*02|',
                    'pipeline_name': 'IGHV3-20*01, IGHV3-20*02', 'max_kdiff': 0.5},
    'IGHD3-3*01': {'gene': 'IGHD3-3', 'seq': IGHD3_SEQUENCE, 'similar': '',
                   'pipeline_name': 'IGHD3-3*01', 'max_kdiff': 1.25},
    'IGHD3-9*01': {'gene': 'IGHD3-9', 'seq': IGHD9_SEQUENCE, 'similar': '',
                   'pipeline_name': 'IGHD3-9*01', 'max_kdiff': 0.3},
    'IGHJ4*01': {'gene': 'IGHJ4', 'seq': IGHJ4_SEQUENCE, 'similar': '',
                 'pipeline_name': 'IGHJ4*01', 'max_kdiff': 0.8},
}

# audit_log.csv rows: allele name -> (joined pipeline names, joined similar names), sorted by name.
EXPECTED_AUDIT_LOG = [
    ('IGHD3-3*01', 'IGHD3-3*01', ''),
    ('IGHD3-9*01', 'IGHD3-9*01', ''),
    ('IGHJ4*01', 'IGHJ4*01', ''),
    ('IGHV3-20*01', 'IGHV3-20*01', ''),
    # Resolved to the *01 row through '.similar', but recorded under its own name in the audit log.
    ('IGHV3-20*02', 'IGHV3-20*02', ''),
]

# GenesDistribution frequencies: (gene name, count_by_clones) -> value. One gene per family except
# IGHD; both D genes are normalised against the shared 'IGHD' family totals.
EXPECTED_GENE_FREQUENCIES = {
    ('IGHV3-20', True): 1.0, ('IGHV3-20', False): 1.0,
    ('IGHD3-3', True): 0.5, ('IGHD3-3', False): 6 / 7,
    ('IGHD3-9', True): 0.5, ('IGHD3-9', False): 1 / 7,
    ('IGHJ4', True): 1.0, ('IGHJ4', False): 1.0,
}

# AllelesSample expectations: allele name -> (kdiff, freq_by_clone, freq_by_seq, count, total_count).
EXPECTED_ALLELES_SAMPLE = {
    'IGHV3-20*01': (0.5, 1, 1, 42, 142),
    'IGHD3-3*01': (1.25, 1, 6, 7, 75),
    'IGHD3-9*01': (0.3, 1, 1, 25, 42),
    'IGHJ4*01': (0.8, 1, 19, 19, 30),
}


def write_input_tree(root):
    """Create the complete synthetic repertoire input tree under root and return its key paths."""

    def write(path, content):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, 'w', encoding='utf-8') as fh:
            fh.write(content)

    work_dir = os.path.join(root, 'work')  # cwd during a build; stage writes that are relative to cwd land here
    ds_dir = os.path.join(root, 'dataset')  # dataset root: upload_path when in_situ=True
    os.makedirs(work_dir, exist_ok=True)
    reference_dir = os.path.join(ds_dir, 'reference')
    samples_root = os.path.join(ds_dir, 'samples', 'P')
    sample_dir = os.path.join(samples_root, 'P_S1_S2')  # new-style layout keyed by the full sample name

    write(os.path.join(reference_dir, 'gene_order.py'), GENE_ORDER_PY)
    reference_allele_entries = [
        # IMGT-style headers: '>NAME|description'; read_reference keys records on the second pipe field.
        ('IGHV3-20*01', IGHV_SEQUENCE),
        ('IGHV3-20*02', IGHV_SEQUENCE),  # same sequence as *01: merged into *01's .similar, no row of its own
        ('IGHD3-3*01', IGHD3_SEQUENCE),
        ('IGHD3-9*01', IGHD9_SEQUENCE),
        ('IGHJ4*01', IGHJ4_SEQUENCE),
    ]
    write(os.path.join(reference_dir, 'IGH_genes.fasta'),
          ''.join('>%s|%s\n%s\n' % (name, name, seq) for name, seq in reference_allele_entries))
    write(os.path.join(reference_dir, 'alias_set_1', 'aliases.fasta'),
          '>IGHV3-20*ALIASX|IGHV3-20*ALIASX\n%s\n' % IGHV_SEQUENCE)
    os.makedirs(os.path.join(reference_dir, 'alias_set_empty'), exist_ok=True)

    write(os.path.join(ds_dir, 'projects.yml'), PROJECTS_YML)
    genotype_file = os.path.join(sample_dir, 'tigger_geno.tsv')
    haplotype_file = os.path.join(sample_dir, HAPLOTYPE_FILENAME)
    write(genotype_file, '\n'.join(['\t'.join(TIGER_HEADER)] + ['\t'.join(row) for row in TIGER_ROWS]) + '\n')
    # process_haplotype records the path only; haplotype tables are not parsed at build time.
    write(haplotype_file, '# placeholder haplotype table\n')

    return SimpleNamespace(root=root, work_dir=work_dir, ds_dir=ds_dir, reference_dir=reference_dir,
                           samples_root=samples_root, sample_dir=sample_dir,
                           projects_yml=os.path.join(ds_dir, 'projects.yml'),
                           gene_order_path=os.path.join(reference_dir, 'gene_order.py'),
                           ref_fasta_path=os.path.join(reference_dir, 'IGH_genes.fasta'),
                           genotype_file=genotype_file, haplotype_file=haplotype_file)


class JobStub:
    """Minimal stand-in for the Celery-style job object create_single_database drives progress on."""

    def __init__(self):
        self.state_calls = []  # (state, value) pairs as recorded by update_state()

    def update_state(self, state=None, meta=None):
        self.state_calls.append((state, meta['value'] if meta else None))


class RepertoireBuildCase(unittest.TestCase):
    """Base class: each test builds its own disposable database from the synthetic tree."""

    def setUp(self):
        self._tmp_root = tempfile.mkdtemp(prefix='digby-issue34-')
        self.addCleanup(shutil.rmtree, self._tmp_root, ignore_errors=True)

    def run_build(self, mutate=None):
        """Build an in-situ database from the synthetic tree; return (success, result, job, tree)."""

        tree = write_input_tree(self._tmp_root)
        if mutate is not None:
            mutate(tree)

        previous_cwd = os.getcwd()
        saved_globals = (deepcopy(genotypes_module.new_alleles), deepcopy(projects_module.compound_genes))
        job = JobStub()
        try:
            # cwd-relative stage writes (allele_audit_log.csv, source provenance file) stay inside this
            # tree, and `git log` runs where no repository exists, so software_commit_id stays None.
            os.chdir(tree.work_dir)
            success, result = create_single_database(job, 'Human', 'IGH', tree.ds_dir, in_situ=True)
        finally:
            os.chdir(previous_cwd)
            genotypes_module.new_alleles.clear()
            genotypes_module.new_alleles.update(saved_globals[0])
            projects_module.compound_genes.clear()
            projects_module.compound_genes.update(saved_globals[1])
        return success, result, job, tree

    def open_reader(self, ds_dir):
        """Open a second reader against the build's db.sqlite3 (never a production database)."""

        engine = create_engine('sqlite:///' + os.path.join(ds_dir, 'db.sqlite3'))
        self.addCleanup(engine.dispose)
        session = sessionmaker(bind=engine)()
        self.addCleanup(session.close)
        return session

    @staticmethod
    def data_row_counts(session):
        """Row counts for every table the builder writes to (Details excluded)."""

        models = [Study, Patient, Sample, TissuePro, SeqProtocol, DataPro, GenoDetection, Gene, Allele,
                  AllelesSample, HaplotypesFile, SamplesHaplotype, GenesDistribution, AlleleAliasSets,
                  AllelesPattern]
        return {model.__tablename__: session.query(model).count() for model in models}

    def assert_no_rows_landed(self, counts):
        for table, count in sorted(counts.items()):
            self.assertEqual(count, 0, '%d rows landed in %s where none should exist' % (count, table))


# --------------------------------------------------------------------------- happy path ---


class RepertoireHappyPath(RepertoireBuildCase):
    """One full build over the approved synthetic dataset; each test asserts one slice of it."""

    def setUp(self):
        super().setUp()
        self.success, self.result, self.job, self.tree = self.run_build()
        self.session = self.open_reader(self.tree.ds_dir)

    def test_build_succeeds_with_expected_stage_sequence_and_result_messages(self):
        self.assertTrue(self.success)
        # Every stage is announced as PENDING progress in the documented order.
        self.assertEqual([state for state, _ in self.job.state_calls], ['PENDING'] * len(EXPECTED_STAGES))
        self.assertEqual([value for _, value in self.job.state_calls], EXPECTED_STAGES)
        # The full message sequence a successful build produces (includes the quirk messages pinned above).
        self.assertEqual(list(self.result), EXPECTED_HAPPY_RESULT)

    def test_schema_is_created_with_expected_rows_per_table(self):
        counts = self.data_row_counts(self.session)
        expected = {
            'study': 1, 'patient': 1, 'sample': 1,  # S3 was deleted; see test_projects_yml_metadata_is_selected
            'tissue_pro': 1, 'seq_protocol': 1, 'geno_detection': 1, 'data_pro': 1,  # one row per study
            'gene': 4,
            # 4 reference alleles + 4 '*Del' markers; no rows for *02/*03 (dedup by identical sequence)
            'allele': 8,
            # Quirk 2: the repeat V call adds no row, so the deduplicated total is 4 not 5.
            'alleles_sample': 4,
            'haplotypes_file': 1, 'samples_haplotype': 1,
            # One gene per family except IGHD; two flag rows (count_by_clones True/False) per gene/sample.
            'genes_distribution': 8,
            # Only alias_set_1 held a FASTA; the empty subdir must not create a row.
            'allele_aliases': 1,
            # V genes only and no non-single-allele alleles, so nothing qualifies for patterns yet.
            'allele_patterns': 0,
        }
        self.assertEqual(counts, expected)

        details = self.session.query(Details).one()
        self.assertEqual((details.dbtype, details.species, details.locus, details.created_by),
                         ('airrseq', 'Human', 'IGH', 'digby_backend'))
        # Provenance runs `git log` in the temp workdir; outside a repository it degrades to None
        # rather than leaking the checkout's commit id into test artifacts.
        self.assertIsNone(details.software_commit_id)
        self.assertIsNone(details.software_branch)
        self.assertIsInstance(details.created_on, datetime)

        novels_path = os.path.join(self.tree.ds_dir, 'novels.fasta')
        self.assertTrue(os.path.isfile(novels_path), 'confidence stage writes novels.fasta even with no novels')
        with open(novels_path, encoding='utf-8') as fh:
            self.assertEqual(fh.read(), '')

    def test_reference_genes_and_alleles_are_selected_as_expected(self):
        gene_rows = {row.name: row for row in self.session.query(Gene).all()}
        # type is gene[0:4]; family is the first '-' segment (or the whole name when there is no dash).
        expected_genes = {
            'IGHV3-20': ('IGHV', 'IGHV3', 0, 0, False),
            'IGHD3-3': ('IGHD', 'IGHD3', 1, 1, True),   # the only entry in PSEUDO_GENES
            'IGHD3-9': ('IGHD', 'IGHD3', 2, 2, False),
            'IGHJ4': ('IGHJ', 'IGHJ4', 3, 3, False),    # absent from ALPHA_ORDER -> fallback counter 3
        }
        self.assertEqual(sorted(gene_rows), sorted(expected_genes))
        for gene_name, (gene_type, family, locus_order, alpha_order, pseudo_gene) in expected_genes.items():
            row = gene_rows[gene_name]
            self.assertEqual(row.type, gene_type)
            self.assertEqual(row.family, family)
            self.assertEqual((row.locus_order, row.alpha_order), (locus_order, alpha_order))
            self.assertEqual(row.species, 'Human')
            self.assertEqual(bool(row.pseudo_gene), pseudo_gene)

        allele_rows = {row.name: row for row in self.session.query(Allele).all()}
        del_names = ['IGHD3-3*Del', 'IGHD3-9*Del', 'IGHJ4*Del', 'IGHV3-20*Del']
        self.assertEqual(sorted(allele_rows), sorted(list(EXPECTED_ALLELES) + del_names))

        gene_ids_by_id = {row.id: row.name for row in self.session.query(Gene).all()}
        alias_columns = ['alias_%d' % n for n in range(1, 10)]
        for allele_name, expectation in EXPECTED_ALLELES.items():
            row = allele_rows[allele_name]
            self.assertEqual(row.seq, expectation['seq'].lower())  # read_reference lowercases sequences on import
            self.assertEqual(row.seq_len, str(len(expectation['seq'])))
            self.assertEqual(gene_ids_by_id[row.gene_id], expectation['gene'])
            self.assertEqual(row.similar, expectation['similar'])
            self.assertEqual(row.pipeline_name, expectation['pipeline_name'])
            self.assertAlmostEqual(float(row.max_kdiff), expectation['max_kdiff'], delta=1e-9)
            self.assertTrue(row.is_single_allele)
            self.assertFalse(bool(row.novel))
            self.assertFalse(bool(row.low_confidence))
            self.assertEqual(row.appears, 1)

        # The first-found alias set (alias_set_1) writes its entry name into the matching allele's
        # alias_1 column; every other allele and every non-matching column stays empty. The *02 row is
        # merged into *01 at import time, so no separate record carries an alias value.
        for allele_name, row in allele_rows.items():
            for column in alias_columns:
                expected_alias = ('IGHV3-20*ALIASX' if (allele_name == 'IGHV3-20*01' and column == 'alias_1')
                                  else None)
                self.assertEqual(getattr(row, column), expected_alias)

        # Dedup quirk: *02 lives only inside *01's .similar; *03 was never called or imported.
        self.assertNotIn('IGHV3-20*02', allele_rows)
        self.assertNotIn('IGHV3-20*03', allele_rows)

        # '*Del' markers are per gene (not per allele), all empty and non-single-allele.
        del_rows = [row for row in allele_rows.values() if row.name.endswith('*Del')]
        self.assertEqual(len(del_rows), 4)
        for row in del_rows:
            self.assertEqual((row.seq, row.seq_len), ('', '0'))
            self.assertFalse(row.is_single_allele)
            self.assertFalse(bool(row.novel))
            self.assertEqual(row.similar, '')
            self.assertEqual(row.pipeline_name, '')
            self.assertAlmostEqual(float(row.max_kdiff), 0.0, delta=1e-9)
            self.assertEqual(row.appears, 0)

    def test_projects_yml_metadata_is_selected(self):
        study = self.session.query(Study).one()
        # Study attributes are non-structured rows in the schema CSV, so the plain projects.yml path
        # can carry them (unlike structured ones such as Subjects.Name).
        self.assertEqual(study.study_name, 'P')
        self.assertEqual((study.num_subjects, study.num_samples), (2, 2))
        # The five non-dotted YML attributes land directly on their mapped Study columns.
        self.assertEqual((study.study_id, study.pub_ids), ('PRJ-SYNTH-001', 'doi.example/synthetic-igh-study'))

        patients = self.session.query(Patient).all()
        self.assertEqual(len(patients), 1)
        self.assertEqual(patients[0].patient_name, 'P_S1')
        self.assertEqual(patients[0].study_id, study.id)

        samples = self.session.query(Sample).all()
        # S3 was dropped for having no genotype file; its Study and Patient rows survive (quirk 1).
        self.assertEqual([row.sample_name for row in samples], ['P_S1_S2'])
        sample = samples[0]
        self.assertEqual(sample.sample_group, '2')  # s_n minus the leading 'S'
        self.assertEqual(sample.genotype, 'samples/P/P_S1_S2/tigger_geno.tsv')  # rewritten relative to ds_dir
        self.assertEqual(sample.study_id, study.id)
        self.assertEqual(sample.patient_id, patients[0].id)

        tissue_pro = self.session.query(TissuePro).get(sample.tissue_pro_id)
        self.assertEqual(tissue_pro.sub_cell_type, 'naive')  # via Samples.Tissue Processing Name -> section lookup
        geno_detection = self.session.query(GenoDetection).get(sample.geno_detection_id)
        self.assertEqual(geno_detection.aligner_tool, 'blast')

    def test_genotype_records_and_audit_log_are_written(self):
        sample_rows = {row.sample_name: row for row in self.session.query(Sample).all()}
        self.assertEqual(list(sample_rows), ['P_S1_S2'])
        allele_names_by_id = {row.id: row.name for row in self.session.query(Allele).all()}

        rows = {allele_names_by_id[record.allele_id]: record
                for record in self.session.query(AllelesSample).all()}
        # Quirk 2: the repeat *02 call added nothing here, so exactly one row per genotyped allele.
        self.assertEqual(sorted(rows), sorted(EXPECTED_ALLELES_SAMPLE))
        for record in rows.values():
            self.assertEqual(record.hap, 'geno')
            self.assertEqual(record.sample_id, sample_rows['P_S1_S2'].id)
        for allele_name, (kdiff, freq_by_clone, freq_by_seq, count, total_count) in EXPECTED_ALLELES_SAMPLE.items():
            record = rows[allele_name]
            self.assertAlmostEqual(float(record.kdiff), kdiff, delta=1e-9)  # DECIMAL round-trip tolerance
            self.assertEqual(record.freq_by_clone, freq_by_clone)
            self.assertEqual(record.freq_by_seq, freq_by_seq)
            self.assertEqual(record.count, count)
            self.assertEqual(record.total_count, total_count)

        audit_path = os.path.join(self.tree.work_dir, 'allele_audit_log.csv')
        self.assertTrue(os.path.isfile(audit_path), 'audit log is written relative to the build cwd')
        with open(audit_path, newline='', encoding='utf-8') as fh:
            audit_rows = [tuple(field.strip() for field in row) for row in csv.reader(fh)]
        # One row per genotyped allele name (including the alias-resolved *02 call); each entry carries
        # its own pipeline names and an empty similar list. The header is asserted separately because
        # a plain sort would place its lowercase first field after every data row.
        self.assertEqual(audit_rows[0], ('allele_name', 'pipeline_names', 'similar_names'))
        self.assertEqual(sorted(audit_rows[1:]), EXPECTED_AUDIT_LOG)

    def test_haplotype_and_gene_frequency_records_are_correct(self):
        haplotype_rows = self.session.query(HaplotypesFile).all()
        self.assertEqual(len(haplotype_rows), 1)
        record = haplotype_rows[0]
        self.assertEqual(record.by_gene, 'IGHJ4.01_IGHJ4.02')
        # No '-' in the parsed gene name, so allele_col1/2 carry an empty prefix.
        self.assertEqual((record.allele_col1, record.allele_col2), ('_IGHJ4.01', '_IGHJ4.02'))
        # recorded as a path relative to ds_dir (same rewrite the sample genotype field gets)
        self.assertEqual(record.file, 'samples/P/P_S1_S2/' + os.path.basename(self.tree.haplotype_file))

        sample_id = self.session.query(Sample).filter(Sample.sample_name == 'P_S1_S2').one().id
        links = self.session.query(SamplesHaplotype).all()
        self.assertEqual(len(links), 1)  # unique (samples_id, haplotypes_file_id) index pins one link
        self.assertEqual((links[0].samples_id, links[0].haplotypes_file_id), (sample_id, record.id))

        distributions = self.session.query(GenesDistribution).all()
        gene_names_by_id = {row.id: row.name for row in self.session.query(Gene).all()}
        seen = {}
        for distribution in distributions:
            key = (gene_names_by_id[distribution.gene_id], bool(distribution.count_by_clones))
            self.assertNotIn(key, seen, 'duplicate GenesDistribution row for %s' % (key,))
            seen[key] = float(distribution.frequency)
        self.assertEqual(sorted(seen), sorted(EXPECTED_GENE_FREQUENCIES))
        for key, value in EXPECTED_GENE_FREQUENCIES.items():
            self.assertAlmostEqual(seen[key], value, delta=1e-9)

    def test_legacy_star_alleles_are_parsed_from_the_file_listing(self):
        legacy_filename = 'P_S1_S2_gene-IGHJ4*01_IGHJ4*02_haplotype.tsv'

        with patch.object(genotypes_module.os, 'listdir', return_value=[legacy_filename]):
            genotypes_module.process_haplotypes_and_stats(
                self.tree.ds_dir, 'Human', 'IGH', self.session)

        relative_path = 'samples/P/P_S1_S2/' + legacy_filename
        record = self.session.query(HaplotypesFile).filter_by(file=relative_path).one()
        self.assertEqual(record.by_gene, 'IGHJ4*01_IGHJ4*02')
        self.assertEqual((record.allele_col1, record.allele_col2), ('_IGHJ4*01', '_IGHJ4*02'))


# ----------------------------------------------------------------------- failure paths ---


class MiAIRRMetadataMerge(unittest.TestCase):
    def test_string_merge_handles_empty_and_nonempty_values(self):
        fields = projects_module.read_definition_data(remove_dots=False)
        for values, expected in [
            ([''], None),
            ([None], None),
            (['', None], None),
            (['', 'first', 'first', None, 'second'], 'first,second'),
        ]:
            with self.subTest(values=values):
                records = {table: {} for table in fields}
                records['Study']['lab_address'] = values
                projects_module.merge_attributes(records, fields)
                self.assertEqual(records['Study']['lab_address'], expected)

    def test_empty_miairr_fields_commit_to_sqlite(self):
        repertoires = [
            {
                'repertoire_id': 'rep1',
                'study': {
                    'study_id': 'PRJ-SYNTH',
                    'inclusion_exclusion_criteria': '',
                    'lab_address': '',
                    'pub_ids': '',
                    'study_description': 'first',
                },
                'subject': {'race': '', 'age_event': ''},
            },
            {
                'repertoire_id': 'rep2',
                'study': {
                    'inclusion_exclusion_criteria': None,
                    'lab_address': '',
                    'pub_ids': '',
                    'study_description': 'second',
                },
                'subject': {'race': None, 'age_event': ''},
            },
        ]
        correspondence = [{
            'vdjbase_name': 'P_I100_S1',
            'airr_file': 'metadata.json',
            'airr_repertoire_id': 'rep1;rep2',
        }]
        fields = projects_module.read_definition_data(remove_dots=False)
        engine = create_engine('sqlite:///:memory:')
        self.addCleanup(engine.dispose)
        Base.metadata.create_all(engine)

        with tempfile.TemporaryDirectory() as directory:
            with open(os.path.join(directory, 'metadata.json'), 'w', encoding='utf-8') as file:
                json.dump({'Repertoire': repertoires}, file)
            with sessionmaker(bind=engine)() as session:
                metadata = projects_module.process_airr_metadata('P', directory, correspondence, fields, session)
                projects_module.process_yml_metadata('P', metadata, {}, fields, session)

                study = session.query(Study).one()
                patient = session.query(Patient).one()
                self.assertEqual(study.study_description, 'first,second')
                self.assertIsNone(study.inclusion_exclusion_criteria)
                self.assertIsNone(study.lab_address)
                self.assertIsNone(study.pub_ids)
                self.assertIsNone(patient.race)
                self.assertIsNone(patient.age_event)
                self.assertEqual(session.query(Sample).one().patient_id, patient.id)


class RepertoireBuildFailures(RepertoireBuildCase):
    """Invalid or incomplete inputs must fail with a meaningful message and no partial writes."""

    def test_missing_gene_order_file_aborts_before_anything_imports(self):
        success, result, job, tree = self.run_build(mutate=lambda t: os.remove(t.gene_order_path))

        self.assertFalse(success)
        self.assertEqual(list(result), ['gene_order.py not found - skipped'])
        self.assertEqual([value for _, value in job.state_calls], ['Importing reference alleles'])

        # The schema exists even though nothing was imported (create_all runs before stage 1), and no
        # later stage ran: every data table is empty, no audit log or novel reference file appears.
        session = self.open_reader(tree.ds_dir)
        self.assert_no_rows_landed(self.data_row_counts(session))
        # Stage 1 failed before anything committed, and the connection closes without one, so even
        # the Details row added ahead of the stages never lands: schema only.
        self.assertEqual(session.query(Details).count(), 0)
        self.assertFalse(os.path.exists(os.path.join(tree.work_dir, 'allele_audit_log.csv')))
        self.assertFalse(os.path.exists(os.path.join(tree.ds_dir, 'novels.fasta')))

    def test_reference_without_fasta_files_aborts(self):
        success, result, job, tree = self.run_build(mutate=lambda t: os.remove(t.ref_fasta_path))

        self.assertFalse(success)
        # Alias subdirs alone do not count as a reference set.
        self.assertEqual(list(result), ['No genes added from reference set - skipped'])
        session = self.open_reader(tree.ds_dir)
        self.assert_no_rows_landed(self.data_row_counts(session))

    def test_projects_yml_without_section_key_aborts_after_reference_import(self):
        def drop_sequence_protocol_section(t):
            with open(t.projects_yml, encoding='utf-8') as fh:
                content = fh.read()
            with open(t.projects_yml, 'w', encoding='utf-8') as fh:
                fh.write(content.replace('  Sequence Protocol: {}\n', ''))

        success, result, job, tree = self.run_build(mutate=drop_sequence_protocol_section)

        self.assertFalse(success)
        # build_yml_metadata indexes all three section objects up front, so a project.yml that omits
        # one unused section aborts the studies stage. Reference alleles (stage 1) had already
        # committed; the metadata stage never returned, so its message is absent too.
        self.assertIn('Reference alleles added', result)
        self.assertIn('Sequence Protocol', result)  # KeyError carries the missing key name
        self.assertNotIn('Processing metadata', result)

        session = self.open_reader(tree.ds_dir)
        counts = self.data_row_counts(session)
        self.assertEqual((counts['gene'], counts['allele']), (4, 4))  # reference set only: no '*Del' markers
        # Only the reference import landed here, so every table a later stage writes must be empty.
        # Derived from data_row_counts rather than re-listing them, so a new table cannot slip past.
        later_stage_tables = sorted(set(counts) - {'gene', 'allele'})
        self.assert_no_rows_landed({table: counts[table] for table in later_stage_tables})
        self.assertFalse(os.path.exists(os.path.join(tree.work_dir, 'allele_audit_log.csv')))

    def test_incomplete_archive_never_reaches_database_creation(self):
        # Only in_situ=False (unzipped upload) paths can reach extract_files; a data.zip without
        # reference/ and samples/ directories must abort before any database is created. create_single_database
        # derives the dataset directory itself, so data.zip goes at uploads/Human/IGH/data.zip.
        ds_dir = os.path.join(self._tmp_root, 'uploads', 'Human', 'IGH')
        os.makedirs(ds_dir)
        with zipfile.ZipFile(os.path.join(ds_dir, 'data.zip'), 'w') as archive:
            archive.writestr('notes.txt', 'a stray file in a broken upload\n')

        # What create_single_database(in_situ=False) treats as upload_path; it derives ds_dir from it.
        upload_root = os.path.join(self._tmp_root, 'uploads')
        previous_cwd = os.getcwd()
        job = JobStub()
        try:
            os.chdir(self._tmp_root)
            success, result = create_single_database(job, 'Human', 'IGH', upload_root, in_situ=False)
        finally:
            os.chdir(previous_cwd)

        self.assertFalse(success)
        # Quirk 3: the formatted message went to a local list that was discarded; the raised error
        # keeps the '%s' placeholder. Pre-existing behaviour, pinned here rather than "fixed".
        self.assertEqual(list(result), ['datafile directory %s not found'])
        self.assertEqual([value for _, value in job.state_calls], ['Unzipping data files'])

        # The archive was extracted before validation; no database exists to write into.
        self.assertTrue(os.path.isfile(os.path.join(ds_dir, 'notes.txt')))
        self.assertFalse(os.path.exists(os.path.join(ds_dir, 'db.sqlite3')))


if __name__ == '__main__':
    unittest.main()
