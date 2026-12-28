"""Genotype computation contracts for /api/repseq/genotype and /api/genomic/genotype.

Issue #31 (python-314-regression-buildout): prove that real allele and genotype assembly produces the
scientific results it is meant to, by exercising the deployed code paths through public requests
against in-memory databases built from the real model metadata — no mocked computation output, and no
blessing of whatever a run happens to return. Every expectation below is derived by hand from the
stated synthetic dataset; where current behaviour looks like an existing ambiguity or quirk, the test
pins it at reference behaviour and says which classification applies, following the treatment
tests/unit/test_system_auth.py gives to unfixed baseline quirks.

Fixtures: one provider per dataset, each with its own engine, so no database, session or cache state
can leak between cases; engines are disposed on teardown. Neither genotype endpoint reads the file
caches that only AllSubjectsGenotypeApi/AllSamplesInfoApi use, so there is no output state to leak
either. Join rows (geno_detection, seq_protocol, tissue_pro, data_pro) are seeded once per database
because both paths cross-join them without an ON clause — a second copy would multiply every row.

Hand-derived repertoire dataset ('IGH', one study, subject P_S1):

    IGHV3-20  -> IGHV3-20*01   documented (novel=False)
    IGHJ4     -> IGHJ4*NOVEL   undocumented (novel=True, sequence TTTTT)
    IGHD3-3   -> IGHD3-3*Del   deletion marker; see the Del test
    IGHG1     -> IGHG1*01      constant gene, skipped by single_genotype's gene[3] filter

Hand-derived genomic dataset ('IGH', one study, subject P_GEN):

    IGHV3-20   -> IGHV3-20*01     functional, documented
    IGHJ4      -> IGHJ4*NOVEL     functional, novel (sequence TTTT)
    IGHG1      -> IGHG1*01        constant gene, skipped by get_gene_type()
    IGHV7-4-1  -> IGHV7-4-1*02    Pseudo; excluded because genomic assembly passes functional=True

Three findings surfaced while deriving these cases; item 1 is resolved, and items 2 and 3 remain pinned
at reference behaviour because no contract may be invented for them here:

  1. Multi-sample subject. single_genotype took samples[0] from a joining query carrying no ORDER BY, so
     which of several samples won was unspecified; in practice insertion order decided it. Resolved by
     issue #78 (option 1, maintainer decision): both paths now order that query by Sample.id DESC, so the
     most recently inserted sample always wins, and the samples left behind are listed as excluded_samples
     rather than dropped silently. No merging contract was invented — exclusion still loses data, but it
     is now visible to the client. Both paths behave identically and are pinned identically:
     test_multi_sample_subject_uses_newest_sample_and_lists_excluded_samples (repertoire) and
     test_genomic_multi_sample_subject_uses_newest_sample_and_lists_excluded_samples (genomic).
  2. Deletions are double-reported by the repertoire path. A *Del allele appears in deleted_genes (the
     gene label) *and* in documented_alleles (the '*Del' name), because single_genotype appends the
     deletion and then still loops row.GENOTYPED_ALLELES.split(','). Classified as a pre-existing
     ambiguous contract: test_deletion_is_reported_as_both_a_deleted_gene_and_an_allele pins it.
  3. Deletions used to be inconsistent between paths: the genomic path had no *Del branch at all, so
     deleted_genes was always empty there while the repertoire path reported both. Resolved by issue
     #77 (option 2, maintainer decision): the genomic path now mirrors the repertoire branch, so both
     paths double-report a *Del allele — once in deleted_genes and again in documented/undocumented
     alleles when the sequence exists. Pinned by
     test_genomic_deletion_is_reported_as_both_a_deleted_gene_and_an_allele; the repertoire
     double-report itself remains pinned at reference behaviour above.

A fourth finding was a crash rather than a contract, and is now resolved (issue #76):
process_genomic_genotype used to call haplotype.split(',') on SampleSequence.haplotype unguarded,
so a sample linked to a sequence whose haplotype column was NULL answered HTTP 500. The same helper
backs single_genotype (/api/genomic/genotype) and the rep genotype reports, so its blast radius
spans all three surfaces. A fix had to decide what a missing haplotype means, not merely tolerate
it: now a NULL or empty value means no haplotypes were recorded for that sample-sequence pair, and
it contributes nothing to the gene's haplotype bookkeeping — never a fabricated label. A gene whose
links carry no haplotype evidence can therefore never be certified fully haplotyped by the rep
reports' 'Only if fully haplotyped' filter; allele assembly is unaffected. Both halves are pinned:
GenomicHaplotypeEvidenceTests at helper level, and
test_null_haplotype_link_still_assembles_the_genotype at endpoint level. The fixtures below still
set haplotypes because real MiAIRR genomic assemblies do carry them.

Ordering: the allele joins carry no ORDER BY, so allele order is insertion order in practice; the
exact-structure comparisons pin that order as reference behaviour. The one ordering exception is the
sample selection described under finding 1, which needs an explicit ORDER BY to be deterministic. Cases
holding more than one allele of a gene use assertCountEqual instead, which does not depend on it —
alleles are joined with ',' inside fake_gene and split back in single_genotype.

No tolerances are used anywhere: every value in these responses is a string, integer or null, so all
assertions are exact comparisons. Floating-point calculation was explicitly excluded from scope — there
is none on this path — which is what the acceptance criteria require before approving any case as a
gate.
"""

import unittest
from unittest.mock import patch

from sqlalchemy import create_engine
from sqlalchemy.orm import sessionmaker

from tests.support import load_app

backend = load_app()

from api.genomic import genomic  # noqa: E402
from api.reports.genotypes import process_genomic_genotype  # noqa: E402
from api.vdjbase import vdjbase  # noqa: E402
from db.genomic_airr_model import DataPro as GenomicDataPro  # noqa: E402
from db.genomic_airr_model import Patient as GenomicPatient, SeqProtocol as GenomicSeqProtocol  # noqa: E402
from db.genomic_airr_model import Sample as GenomicSample, Study as GenomicStudy  # noqa: E402
from db.genomic_airr_model import TissuePro as GenomicTissuePro  # noqa: E402
from db.genomic_db import Base as GenomicBase, Gene as GenomicGene  # noqa: E402
from db.genomic_db import SampleSequence as GenomicSampleSequence, Sequence as GenomicSequence  # noqa: E402
from db.vdjbase_airr_model import DataPro, GenoDetection, Patient, SeqProtocol, Sample, Study  # noqa: E402
from db.vdjbase_airr_model import TissuePro  # noqa: E402
from db.vdjbase_model import Allele, AllelesSample, Base, Gene  # noqa: E402


class InMemoryDatabase:
    """Stand-in for the deployed content provider each genotype endpoint consumes.

    One engine per instance owns a private in-memory SQLite database created from the shared model
    metadata; get_session() hands out sessions bound to it, matching the ContentProvider contract.
    Rows are seeded through one long-lived session so committed objects stay readable afterwards.
    """

    #: Models whose single row every sample must be wired to, in seed order.
    JOIN_MODELS = ()

    def __init__(self, base):
        self.engine = create_engine('sqlite://')
        base.metadata.create_all(self.engine)
        self._session_factory = sessionmaker(bind=self.engine)
        # One long-lived seeding session keeps committed objects readable afterwards.
        self._seed_session = self._session_factory()
        self._join_ids = None

    def get_session(self):
        return self._session_factory()

    def seed(self, obj):
        """Commit one object into the private database and return it."""

        self._seed_session.add(obj)
        self._seed_session.commit()
        return obj

    @property
    def join_ids(self):
        """The one set of join rows every sample in this database needs; seeded once."""

        if self._join_ids is None:
            rows = [model(**values) for model, values in zip(type(self).JOIN_MODELS, self.join_row_values())]
            self._join_ids = {row.__table__.name: self.seed(row).id for row in rows}
        return self._join_ids

    def join_row_values(self):
        """One kwargs dict per join model, in JOIN_MODELS order."""

        raise NotImplementedError


class RepertoireDatabase(InMemoryDatabase):
    """A repertoire dataset provider, with optional geno_detection wiring.

    geno_tool/geno_ver and the three aligner_reference columns drive every scientific field of the
    genotype response; leaving them unset is the incomplete-metadata case pinned separately.
    """

    JOIN_MODELS = (GenoDetection, SeqProtocol, TissuePro, DataPro)

    def __init__(self, **geno_detection):
        super().__init__(Base)
        self._geno_detection = dict(geno_detection)

    def join_row_values(self):
        """geno_detection takes every wiring column; seq_protocol/tissue_pro/data_pro take none."""

        return (self._geno_detection,) + ({},) * 3


class GenomicDatabase(InMemoryDatabase):
    """A genomic dataset provider, with an optional germline database reference.

    DataPro.germline_database supplies every germline_set_ref value on the genomic path; leaving it
    unset is null rather than absent. This provider has no geno_detection, so samples are wired only
    to the three remaining join rows.
    """

    JOIN_MODELS = (GenomicSeqProtocol, GenomicTissuePro, GenomicDataPro)

    def __init__(self, **data_pro):
        super().__init__(GenomicBase)
        self._data_pro = dict(data_pro)

    def join_row_values(self):
        """germline_database belongs on the data_pro row, so it is seeded last."""

        return ({}, {}, self._data_pro)


def seed_repertoire_subject(db, subject, sample_names):
    """Wire the study/patient/sample rows genotype assembly reads for one repertoire subject.

    Returns {sample_name: Sample} so a case can pick which sample its alleles hang off, or reach for
    every sample when pinning multi-sample behaviour.
    """

    study_row = db.seed(Study(study_name='DIGBY_STUDY'))
    patient_row = db.seed(Patient(patient_name=subject, study_id=study_row.id))
    return {name: db.seed(Sample(id=None, sample_name=name, study_id=study_row.id,
                                 patient_id=patient_row.id, geno_detection_id=db.join_ids['geno_detection'],
                                 seq_protocol_id=db.join_ids['seq_protocol'], tissue_pro_id=db.join_ids['tissue_pro'],
                                 data_pro_id=db.join_ids['data_pro'])) for name in sample_names}


def seed_genomic_subject(db, subject, sample_names):
    """The genomic equivalent: separate model classes, and no geno_detection column on Sample."""

    study_row = db.seed(GenomicStudy(study_name='DIGBY_STUDY'))
    patient_row = db.seed(GenomicPatient(patient_name=subject, study_id=study_row.id))
    return {name: db.seed(GenomicSample(id=None, sample_name=name, study_id=study_row.id,
                                        patient_id=patient_row.id, seq_protocol_id=db.join_ids['seq_protocol'],
                                        tissue_pro_id=db.join_ids['tissue_pro'], data_pro_id=db.join_ids['data_pro']))
            for name in sample_names}


def make_gene(db, name, gene_type, family, pseudo=False):
    """A repertoire Gene row; type/family/species are non-nullable in the model."""

    return db.seed(Gene(name=name, type=gene_type, family=family, species='Homo sapiens', pseudo_gene=pseudo))


def make_genomic_gene(db, name, gene_type, family):
    """A genomic Gene row; only name/type/family are non-nullable here."""

    return db.seed(GenomicGene(name=name, type=gene_type, family=family))


def make_allele(db, gene_row, name, novel=False, sequence='ATCG'):
    """A repertoire Allele row; seq is what the undocumented-alleles branch reads back."""

    return db.seed(Allele(name=name, pipeline_name='', seq_len=str(len(sequence)), similar='', appears=1,
                          gene_id=gene_row.id, is_single_allele=True, low_confidence=False, novel=novel,
                          seq=sequence, max_kdiff=0))


def link_allele(db, allele_row, sample_row):
    """Attach an allele to a repertoire sample through AllelesSample."""

    db.seed(AllelesSample(allele_id=allele_row.id, sample_id=sample_row.id, patient_id=sample_row.patient_id,
                          hap='geno', kdiff=0.0, count=10, freq_by_clone=2, freq_by_seq=3, total_count=50))


def documented_allele(label, germline_set_ref):
    """One documented allele entry, exactly as single_genotype builds it."""

    return {'label': label, 'germline_set_ref': germline_set_ref, 'phasing': 0}


def undocumented_allele(allele_name, germline_set_ref, sequence):
    """One undocumented allele entry; the two extra keys are what novel alleles expose."""

    return {'allele_name': allele_name, 'germline_set_ref': germline_set_ref, 'phasing': 0, 'sequence': sequence}


def make_genomic_sequence(db, gene_row, name, functional='Functional', novel=False, sequence='ATCG'):
    """A genomic reference Sequence row; 'REGION' is what the assembly query filters on."""

    return db.seed(GenomicSequence(name=name, imgt_name=name, type='REGION', functional=functional, novel=novel,
                                   sequence=sequence, gene_id=gene_row.id))


def make_novel_genomic_sequence(db, gene_row, name, sequence='TTTT'):
    """A genomic reference Sequence flagged novel, carrying the sequence the response must echo back."""

    return make_genomic_sequence(db, gene_row, name, novel=True, sequence=sequence)


def make_pseudo_genomic_sequence(db, gene_row, name):
    """A non-functional genomic reference sequence; the genomic assembly filter must drop it."""

    return make_genomic_sequence(db, gene_row, name, functional='Pseudo')


def link_genomic_sequence(db, sample_row, sequence_row, haplotype='h0,h1'):
    """Attach a genomic reference sequence to a sample through SampleSequence.

    Pass haplotype=None when the link carries no recorded haplotypes; GenomicHaplotypeEvidenceTests
    pins what that state means for assembly and the fully-haplotyped filter.
    """

    db.seed(GenomicSampleSequence(sample_id=sample_row.id, sequence_id=sequence_row.id, haplotype=haplotype))


class GenotypeRequestFixture(unittest.TestCase):
    """Shared case fixture: config patch, Flask test client and per-case engine cleanup.

    Subclasses add the species/dataset map patches their endpoint reads; each case then builds only
    the providers it needs through dataset(), which registers them for teardown and keys them by locus.
    """

    def setUp(self):
        self._databases = []
        config_patch = patch.dict(backend.app.config, JWT_USER='', JWT_PASSWORD='')
        config_patch.start()
        self.addCleanup(config_patch.stop)
        self.client = backend.app.test_client()

    def tearDown(self):
        for database in self._databases:
            database.engine.dispose()

    def make_database(self, factory, **values):
        """Create one provider and register its engine for disposal after the case."""

        database = factory(**values)
        self._databases.append(database)
        return database


class RepertoireGenotypeFixture(GenotypeRequestFixture):
    """Fixtures that exercise GenotypeApi.get through /api/repseq/genotype."""

    def setUp(self):
        super().setUp()
        # Endpoints read {species: {dataset: provider}}, so the fixture seeds a species map.
        self.databases = {'Human': {}}
        dbs_patch = patch.object(vdjbase, 'vdjbase_dbs', self.databases)
        dbs_patch.start()
        self.addCleanup(dbs_patch.stop)

    def dataset(self, locus='IGH', **geno_detection):
        """Add one repertoire dataset provider under the given locus key."""

        database = self.make_database(RepertoireDatabase, **geno_detection)
        self.databases['Human'][locus] = database
        return database


class GenomicGenotypeFixture(GenotypeRequestFixture):
    """Fixtures that exercise GenotypeApi.get through /api/genomic/genotype."""

    def setUp(self):
        super().setUp()
        # Endpoints read {species: {dataset: provider}}, so the fixture seeds a species map.
        self.databases = {'Human': {}}
        dbs_patch = patch.object(genomic, 'genomic_dbs', self.databases)
        dbs_patch.start()
        self.addCleanup(dbs_patch.stop)

    def dataset(self, locus='IGH', **data_pro):
        """Add one genomic dataset provider under the given locus key."""

        database = self.make_database(GenomicDatabase, **data_pro)
        self.databases['Human'][locus] = database
        return database


class RepertoireGenotypeTests(RepertoireGenotypeFixture):
    """Ordinary, empty/invalid and boundary behaviour of real repertoire genotype assembly."""

    def ordinary_dataset(self, subject='P_S1', sample_name='samples_S001'):
        """One study, one subject, one sample; genes and alleles as documented in the docstring.

        geno_detection is fully wired so every scientific field compares non-null; a case that calls
        dataset() with no wiring pins the incomplete-metadata fields instead.
        """

        db = self.dataset(geno_tool='Tigger', geno_ver='3.1.7', aligner_reference_v='IGHV-20241001',
                          aligner_reference_d='IGHD-20241001', aligner_reference_j='IGHJ-20241001')
        sample_row = seed_repertoire_subject(db, subject, [sample_name])[sample_name]
        v_gene = make_gene(db, 'IGHV3-20', 'IGHV', 'IGHV3')
        j_gene = make_gene(db, 'IGHJ4', 'IGHJ', 'IGHJ')
        c_gene = make_gene(db, 'IGHG1', 'IGHC', 'IGHG')  # constant gene: reported nowhere
        link_allele(db, make_allele(db, v_gene, 'IGHV3-20*01'), sample_row)
        link_allele(db, make_allele(db, j_gene, 'IGHJ4*NOVEL', novel=True, sequence='TTTTT'), sample_row)
        link_allele(db, make_allele(db, c_gene, 'IGHG1*01', sequence='GGGG'), sample_row)
        return db

    def test_ordinary_subject_returns_exact_genotype_set_contract(self):
        self.ordinary_dataset()
        response = self.client.get('/api/repseq/genotype/Human/P_S1')

        self.assertEqual(200, response.status_code)
        entry = response.get_json()['GenotypeSet']['genotype_class_list'][0]

        # A documented allele carries only label/ref/phasing; an undocumented one additionally carries
        # the sequence read back from Allele.seq.
        expected_documented = [{'label': 'IGHV3-20*01', 'germline_set_ref': 'IGHV-20241001', 'phasing': 0}]
        expected_undocumented = [undocumented_allele('IGHJ4*NOVEL', 'IGHJ-20241001', 'TTTTT')]
        expected_entry = {'receptor_genotype_id': 'Tigger_genotype_samples_S001_IGH', 'locus': 'IGH',
                          'documented_alleles': expected_documented, 'undocumented_alleles': expected_undocumented,
                          'deleted_genes': [], 'inference_process': 'repertoire_sequencing',
                          'genotyping_tool': 'Tigger', 'genotyping_tool_version': '3.1.7'}

        expected_set = {'receptor_genotype_set_id': 'Tigger_genotype_set_P_S1', 'genotype_class_list': [entry]}
        self.assertEqual({'GenotypeSet': expected_set}, response.get_json())
        # The key set is part of the contract: nothing extra, nothing missing.
        self.assertEqual(set(expected_entry), set(entry))

    def test_multi_allele_gene_is_reported_once_with_both_labels(self):
        db = self.dataset()
        sample_row = seed_repertoire_subject(db, 'P_S2', ['samples_S002'])['samples_S002']
        v_gene = make_gene(db, 'IGHV3-20', 'IGHV', 'IGHV3')
        # Two alleles of one gene: fake_gene joins them with ',' and single_genotype splits them back.
        link_allele(db, make_allele(db, v_gene, 'IGHV3-20*01'), sample_row)
        link_allele(db, make_allele(db, v_gene, 'IGHV3-20*02'), sample_row)

        response = self.client.get('/api/repseq/genotype/Human/P_S2')
        entry = response.get_json()['GenotypeSet']['genotype_class_list'][0]

        self.assertEqual(200, response.status_code)
        self.assertCountEqual(['IGHV3-20*01', 'IGHV3-20*02'], [item['label'] for item in entry['documented_alleles']])
        self.assertEqual([], entry['undocumented_alleles'])

    def test_pseudogene_allele_is_included_in_repertoire_genotype(self):
        db = self.dataset()
        sample_row = seed_repertoire_subject(db, 'P_PSEUDO', ['samples_P001'])['samples_P001']
        pseudo_gene = make_gene(db, 'IGHV7-4-1', 'IGHV', 'IGHV7', pseudo=True)
        link_allele(db, make_allele(db, pseudo_gene, 'IGHV7-4-1*02'), sample_row)

        response = self.client.get('/api/repseq/genotype/Human/P_PSEUDO')
        entry = response.get_json()['GenotypeSet']['genotype_class_list'][0]

        # Repertoire assembly calls process_repseq_genotype with functional=False, so pseudogenes are
        # kept; the genomic path excludes them. That asymmetry is intended behaviour, not a bug.
        self.assertEqual(200, response.status_code)
        self.assertCountEqual(['IGHV7-4-1*02'], [item['label'] for item in entry['documented_alleles']])

    def test_deletion_is_reported_as_both_a_deleted_gene_and_an_allele(self):
        db = self.dataset(geno_tool='Tigger', geno_ver='3.1.7')
        sample_row = seed_repertoire_subject(db, 'P_DEL', ['samples_D001'])['samples_D001']
        d_gene = make_gene(db, 'IGHD3-3', 'IGHD', 'IGHD')
        link_allele(db, make_allele(db, d_gene, 'IGHD3-3*Del', sequence=''), sample_row)

        response = self.client.get('/api/repseq/genotype/Human/P_DEL')
        entry = response.get_json()['GenotypeSet']['genotype_class_list'][0]

        # Pinned at reference behaviour: one gene reported twice — once as a deletion, once as an allele —
        # classified as an undocumented ambiguous contract pending a maintainer decision.
        self.assertEqual(200, response.status_code)
        self.assertEqual([{'label': 'IGHD3-3', 'germline_set_ref': None, 'phasing': 0}], entry['deleted_genes'])
        self.assertCountEqual(['IGHD3-3*Del'], [item['label'] for item in entry['documented_alleles']])

    def test_geno_detection_fields_are_null_when_unwired(self):
        db = self.dataset()  # No geno_tool/geno_ver/aligner_reference wiring.
        sample_row = seed_repertoire_subject(db, 'P_NULL', ['samples_N001'])['samples_N001']
        v_gene = make_gene(db, 'IGHV3-20', 'IGHV', 'IGHV3')
        link_allele(db, make_allele(db, v_gene, 'IGHV3-20*01'), sample_row)

        response = self.client.get('/api/repseq/genotype/Human/P_NULL')

        # Incomplete metadata still produces a genotype; the provenance fields are null, not absent.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'receptor_genotype_id': 'Tigger_genotype_samples_N001_IGH', 'locus': 'IGH',
                          'documented_alleles': [{'label': 'IGHV3-20*01', 'germline_set_ref': None,
                                                  'phasing': 0}],
                          'undocumented_alleles': [], 'deleted_genes': [],
                          'inference_process': 'repertoire_sequencing', 'genotyping_tool': None,
                          'genotyping_tool_version': None}, response.get_json()['GenotypeSet']['genotype_class_list'][0])

    def test_subject_present_in_only_one_dataset_returns_single_entry(self):
        dataset_igh = self.dataset()  # P_S1 lives here.
        seed_repertoire_subject(dataset_igh, 'P_S1', ['samples_S001'])
        self.dataset(locus='IGK')  # An empty IGK dataset: no study, so this subject cannot appear in it.

        response = self.client.get('/api/repseq/genotype/Human/P_S1')
        genotype_set = response.get_json()['GenotypeSet']

        # Pinned at reference behaviour: one entry per dataset that actually holds the subject, and the
        # empty dataset map entry contributes nothing.
        self.assertEqual(200, response.status_code)
        self.assertEqual(1, len(genotype_set['genotype_class_list']))
        entry = genotype_set['genotype_class_list'][0]
        self.assertEqual('Tigger_genotype_samples_S001_IGH', entry['receptor_genotype_id'])
        self.assertEqual('IGH', entry['locus'])

    def test_subject_present_in_multiple_datasets_returns_one_entry_per_dataset(self):
        seed_repertoire_subject(self.dataset(), 'P_BOTH', ['samples_B001'])
        seed_repertoire_subject(self.dataset(locus='IGK'), 'P_BOTH', ['samples_B002'])

        response = self.client.get('/api/repseq/genotype/Human/P_BOTH')
        genotype_set = response.get_json()['GenotypeSet']
        genotype_class_list = genotype_set['genotype_class_list']

        # Both entries share the subject-derived set id while each carries its own sample-derived
        # genotype id; that naming asymmetry is real and pinned so a refactor cannot silently flip it.
        self.assertEqual(200, response.status_code)
        self.assertEqual('Tigger_genotype_set_P_BOTH', genotype_set['receptor_genotype_set_id'])
        reported = [{'locus': item['locus'], 'receptor_genotype_id': item['receptor_genotype_id']}
                    for item in genotype_class_list]
        self.assertCountEqual([{'locus': 'IGH', 'receptor_genotype_id': 'Tigger_genotype_samples_B001_IGH'},
                               {'locus': 'IGK', 'receptor_genotype_id': 'Tigger_genotype_samples_B002_IGK'}],
                              reported)

    def test_multi_sample_subject_uses_newest_sample_and_lists_excluded_samples(self):
        db = self.dataset(geno_tool='Tigger', geno_ver='3.1.7')
        samples = seed_repertoire_subject(db, 'P_MULTI', ['samples_M001', 'samples_M002'])
        v_gene = make_gene(db, 'IGHV3-20', 'IGHV', 'IGHV3')
        j_gene = make_gene(db, 'IGHJ4', 'IGHJ', 'IGHJ')
        link_allele(db, make_allele(db, j_gene, 'IGHJ4*NOVEL', novel=True, sequence='TTTT'), samples['samples_M002'])
        link_allele(db, make_allele(db, v_gene, 'IGHV3-20*01'), samples['samples_M001'])

        response = self.client.get('/api/repseq/genotype/Human/P_MULTI')
        genotype_set = response.get_json()['GenotypeSet']
        class_list = genotype_set['genotype_class_list']

        # Deterministic: ORDER BY Sample.id DESC picks the most recently inserted sample (M002).
        # The other sample's alleles are excluded, and the exclusion is now visible via excluded_samples.
        self.assertEqual(200, response.status_code)
        self.assertEqual('Tigger_genotype_set_P_MULTI', genotype_set['receptor_genotype_set_id'])
        self.assertEqual(1, len(class_list))
        entry = class_list[0]
        self.assertEqual('Tigger_genotype_samples_M002_IGH', entry['receptor_genotype_id'])
        self.assertEqual('IGH', entry['locus'])
        self.assertCountEqual(['IGHJ4*NOVEL'], [item['allele_name'] for item in entry['undocumented_alleles']])
        self.assertEqual([], entry['documented_alleles'])
        self.assertEqual(['samples_M001'], entry['excluded_samples'])

    def test_subject_without_allele_links_returns_empty_genotype_entry(self):
        seed_repertoire_subject(self.dataset(), 'P_EMPTY', ['samples_E001'])  # no allele links at all

        response = self.client.get('/api/repseq/genotype/Human/P_EMPTY')

        # "Empty" is a valid result, not a failure: the subject exists but carries no genotype.
        self.assertEqual(200, response.status_code)
        expected_entry = {'receptor_genotype_id': 'Tigger_genotype_samples_E001_IGH', 'locus': 'IGH',
                          'documented_alleles': [], 'undocumented_alleles': [], 'deleted_genes': [],
                          'inference_process': 'repertoire_sequencing', 'genotyping_tool': None,
                          'genotyping_tool_version': None}
        expected_set = {'receptor_genotype_set_id': 'Tigger_genotype_set_P_EMPTY',
                        'genotype_class_list': [expected_entry]}
        self.assertEqual({'GenotypeSet': expected_set}, response.get_json())

    def test_unknown_subject_returns_404_with_null_body(self):
        self.dataset()

        response = self.client.get('/api/repseq/genotype/Human/P_NOBODY')

        # flask-restx serialises the (None, 404) tuple as JSON null; that body is part of the contract
        # even though no payload carries scientific meaning.
        self.assertEqual(404, response.status_code)
        self.assertIsNone(response.get_json())

    def test_unusable_species_or_dataset_map_returns_404(self):
        with patch.object(vdjbase, 'vdjbase_dbs', {'Human': {}}):
            empty_datasets = self.client.get('/api/repseq/genotype/Human/IGH')
        with patch.object(vdjbase, 'vdjbase_dbs', {}):
            unknown_species = self.client.get('/api/repseq/genotype/Mouse/P_S1')

        # Both collapse to the same (None, 404): an empty dataset map and a subject absent from it are
        # indistinguishable to the client.
        self.assertEqual(404, empty_datasets.status_code)
        self.assertIsNone(empty_datasets.get_json())
        self.assertEqual(404, unknown_species.status_code)
        self.assertIsNone(unknown_species.get_json())


class GenomicGenotypeTests(GenomicGenotypeFixture):
    """Ordinary and boundary behaviour of real genomic genotype assembly."""

    def ordinary_dataset(self, subject='P_GEN', sample_name='samples_G001'):
        """One study, one subject, one sample; sequences as documented in the docstring."""

        db = self.dataset(germline_database='IMGT_reference_2024')
        sample_row = seed_genomic_subject(db, subject, [sample_name])[sample_name]
        v_gene = make_genomic_gene(db, 'IGHV3-20', 'IGHV', 'IGHV3')
        j_gene = make_genomic_gene(db, 'IGHJ4', 'IGHJ', 'IGHJ')
        c_gene = make_genomic_gene(db, 'IGHG1', 'IGHC', 'IGHG')  # constant gene: reported nowhere
        link_genomic_sequence(db, sample_row, make_genomic_sequence(db, v_gene, 'IGHV3-20*01'))
        link_genomic_sequence(db, sample_row, make_novel_genomic_sequence(db, j_gene, 'IGHJ4*NOVEL'))
        link_genomic_sequence(db, sample_row, make_genomic_sequence(db, c_gene, 'IGHG1*01'))
        return db

    def test_ordinary_subject_returns_exact_genotype_set_contract(self):
        self.ordinary_dataset()
        response = self.client.get('/api/genomic/genotype/Human/P_GEN')

        self.assertEqual(200, response.status_code)
        entry = response.get_json()['GenotypeSet']['genotype_class_list'][0]

        # germline_set_ref comes from DataPro.germline_database on this path, and it is used for both the
        # V and J entries.
        expected_documented = [documented_allele('IGHV3-20*01', 'IMGT_reference_2024')]
        expected_undocumented = [undocumented_allele('IGHJ4*NOVEL', 'IMGT_reference_2024', 'TTTT')]
        expected_entry = {'receptor_genotype_id': 'IGenotyper_genotype_P_GEN_IGH', 'locus': 'IGH',
                          'documented_alleles': expected_documented, 'undocumented_alleles': expected_undocumented,
                          'deleted_genes': [], 'inference_process': 'genomic_sequencing',
                          'genotyping_tool': 'IGenotyper'}

        self.assertEqual({'GenotypeSet': {'receptor_genotype_set_id': 'Genomic_genotype_set_P_GEN',
                                          'genotype_class_list': [entry]}}, response.get_json())
        # The genomic response carries no genotyping_tool_version key at all, unlike the repertoire one.
        self.assertEqual(set(expected_entry), set(entry))

    def test_genomic_multi_sample_subject_uses_newest_sample_and_lists_excluded_samples(self):
        db = self.dataset(germline_database='IMGT_reference_2024')
        samples = seed_genomic_subject(db, 'P_MULTI_GEN', ['samples_MG001', 'samples_MG002'])
        v_gene = make_genomic_gene(db, 'IGHV3-20', 'IGHV', 'IGHV3')
        j_gene = make_genomic_gene(db, 'IGHJ4', 'IGHJ', 'IGHJ')
        documented_v_allele = make_genomic_sequence(db, v_gene, 'IGHV3-20*01')
        novel_j_allele = make_novel_genomic_sequence(db, j_gene, 'IGHJ4*NOVEL', sequence='TTTT')
        link_genomic_sequence(db, samples['samples_MG001'], documented_v_allele)
        link_genomic_sequence(db, samples['samples_MG002'], novel_j_allele)

        response = self.client.get('/api/genomic/genotype/Human/P_MULTI_GEN')
        genotype_set = response.get_json()['GenotypeSet']
        class_list = genotype_set['genotype_class_list']

        # Mirror of the repertoire multi-sample case, so both genotype paths are pinned to issue #78's
        # decision: ORDER BY Sample.id DESC picks the most recently inserted sample (samples_MG002), and
        # samples_MG001's allele is excluded but visible. The ordinary case above pins that excluded_samples
        # is absent when a subject holds one sample; no merging contract was invented for this case.
        self.assertEqual(200, response.status_code)
        self.assertEqual('Genomic_genotype_set_P_MULTI_GEN', genotype_set['receptor_genotype_set_id'])
        self.assertEqual(1, len(class_list))
        entry = class_list[0]
        self.assertEqual('IGenotyper_genotype_P_MULTI_GEN_IGH', entry['receptor_genotype_id'])
        self.assertEqual('IGH', entry['locus'])
        self.assertEqual([], entry['documented_alleles'])
        self.assertEqual([undocumented_allele('IGHJ4*NOVEL', 'IMGT_reference_2024', 'TTTT')],
                         entry['undocumented_alleles'])
        self.assertEqual([], entry['deleted_genes'])
        self.assertEqual(['samples_MG001'], entry['excluded_samples'])

    def test_non_functional_sequence_is_excluded_from_genomic_genotype(self):
        db = self.dataset(germline_database='IMGT_reference_2024')
        sample_row = seed_genomic_subject(db, 'P_PSEUDO_GEN', ['samples_PG001'])['samples_PG001']
        pseudo_gene = make_genomic_gene(db, 'IGHV7-4-1', 'IGHV', 'IGHV7')
        link_genomic_sequence(db, sample_row, make_pseudo_genomic_sequence(db, pseudo_gene, 'IGHV7-4-1*02'))

        response = self.client.get('/api/genomic/genotype/Human/P_PSEUDO_GEN')
        entry = response.get_json()['GenotypeSet']['genotype_class_list'][0]

        # Genomic assembly passes functional=True, so only 'Functional' sequences survive; the repertoire
        # path keeps pseudogenes. Pinned on both sides by their own tests.
        self.assertEqual(200, response.status_code)
        self.assertEqual([], entry['documented_alleles'])
        self.assertEqual([], entry['undocumented_alleles'])

    def test_genomic_deletion_is_reported_as_both_a_deleted_gene_and_an_allele(self):
        db = self.dataset(germline_database='IMGT_reference_2024')
        sample_row = seed_genomic_subject(db, 'P_DEL_GEN', ['samples_DG001'])['samples_DG001']
        d_gene = make_genomic_gene(db, 'IGHD3-3', 'IGHD', 'IGHD')
        link_genomic_sequence(db, sample_row, make_genomic_sequence(db, d_gene, 'IGHD3-3*Del'))

        response = self.client.get('/api/genomic/genotype/Human/P_DEL_GEN')
        entry = response.get_json()['GenotypeSet']['genotype_class_list'][0]

        # Issue #77 (option 2): the genomic path mirrors the repertoire *Del branch, so a deletion is
        # reported twice on this path too — once as a deleted gene (germline_set_ref from the data_pro
        # wiring), and again in documented_alleles because sequence 'IGHD3-3*Del' exists as documented.
        self.assertEqual(200, response.status_code)
        self.assertEqual([{'label': 'IGHD3-3', 'germline_set_ref': 'IMGT_reference_2024', 'phasing': 0}],
                         entry['deleted_genes'])
        self.assertCountEqual(['IGHD3-3*Del'], [item['label'] for item in entry['documented_alleles']])

    def test_unwired_germline_database_yields_null_references(self):
        db = self.dataset()  # No germline_database on data_pro.
        sample_row = seed_genomic_subject(db, 'P_NULL_GEN', ['samples_NG001'])['samples_NG001']
        v_gene = make_genomic_gene(db, 'IGHV3-20', 'IGHV', 'IGHV3')
        link_genomic_sequence(db, sample_row, make_genomic_sequence(db, v_gene, 'IGHV3-20*01'))

        response = self.client.get('/api/genomic/genotype/Human/P_NULL_GEN')

        # Missing reference provenance is null on the genomic path too, so an incomplete deployment still
        # yields a genotype rather than dropping allele entries.
        self.assertEqual(200, response.status_code)
        entry = response.get_json()['GenotypeSet']['genotype_class_list'][0]

        expected_entry = {'receptor_genotype_id': 'IGenotyper_genotype_P_NULL_GEN_IGH', 'locus': 'IGH',
                          'documented_alleles': [documented_allele('IGHV3-20*01', None)],
                          'undocumented_alleles': [], 'deleted_genes': [],
                          'inference_process': 'genomic_sequencing', 'genotyping_tool': 'IGenotyper'}

        self.assertEqual(expected_entry, entry)

    def test_unknown_subject_returns_404_with_null_body(self):
        self.dataset()

        response = self.client.get('/api/genomic/genotype/Human/P_NOBODY')

        self.assertEqual(404, response.status_code)
        self.assertIsNone(response.get_json())

    def test_unusable_species_or_dataset_map_returns_404(self):
        with patch.object(genomic, 'genomic_dbs', {'Human': {}}):
            empty_datasets = self.client.get('/api/genomic/genotype/Human/IGH')
        with patch.object(genomic, 'genomic_dbs', {}):
            unknown_species = self.client.get('/api/genomic/genotype/Mouse/IGH')

        # Same collapse as the repertoire path: an unknown species and a species with no datasets are
        # indistinguishable to the client.
        self.assertEqual(404, empty_datasets.status_code)
        self.assertIsNone(empty_datasets.get_json())
        self.assertEqual(404, unknown_species.status_code)
        self.assertIsNone(unknown_species.get_json())

    def test_null_haplotype_link_still_assembles_the_genotype(self):
        db = self.dataset(germline_database='IMGT_reference_2024')
        sample_row = seed_genomic_subject(db, 'P_GEN_NH', ['samples_GN001'])['samples_GN001']
        v_gene = make_genomic_gene(db, 'IGHV3-20', 'IGHV', 'IGHV3')
        link_genomic_sequence(db, sample_row, make_genomic_sequence(db, v_gene, 'IGHV3-20*01'), haplotype=None)

        response = self.client.get('/api/genomic/genotype/Human/P_GEN_NH')

        # A NULL sample_sequence.haplotype means no haplotypes were recorded for that link (issue
        # #76): the allele is still assembled and reported, with no fabricated haplotype evidence.
        self.assertEqual(200, response.status_code)
        entry = response.get_json()['GenotypeSet']['genotype_class_list'][0]

        self.assertEqual([documented_allele('IGHV3-20*01', 'IMGT_reference_2024')], entry['documented_alleles'])


class GenomicHaplotypeEvidenceTests(GenomicGenotypeFixture):
    """What missing haplotype records do to assembly, via process_genomic_genotype directly.

    The fully_haplotyped filter in the rep genotype and heatmap reports is the only consumer of the
    haplotype bookkeeping, and those reports also need an external R renderer, which no
    self-contained test can provide; that leaves exactly one surface left to pin, and it is pinned
    at helper level here. The allele-level endpoint behaviour is covered separately by
    GenomicGenotypeTests.test_null_haplotype_link_still_assembles_the_genotype.
    """

    def linked_dataset(self, subject, sample_name, haplotype):
        """One study, one subject, one functional documented sequence linked with this haplotype."""

        db = self.dataset()
        sample_row = seed_genomic_subject(db, subject, [sample_name])[sample_name]
        v_gene = make_genomic_gene(db, 'IGHV3-20', 'IGHV', 'IGHV3')
        link_genomic_sequence(db, sample_row, make_genomic_sequence(db, v_gene, 'IGHV3-20*01'), haplotype=haplotype)
        return db

    def test_missing_haplotype_evidence_is_not_certified_fully_haplotyped(self):
        db = self.linked_dataset('P_GEN_H1', 'samples_GNH01', None)
        genotype = process_genomic_genotype('samples_GNH01', [], db.get_session(), True, True)

        # The only link carries no haplotype evidence, so the gene has zero recorded haplotypes and
        # fails the >=2 rule: 'Only if fully haplotyped' output must never claim it was. Recorded
        # haplotypes ('h0,h1') take the ordinary path and are exercised by every other case here.
        self.assertTrue(genotype.empty)

    def test_missing_haplotype_evidence_still_assembles_the_allele(self):
        db = self.linked_dataset('P_GEN_H2', 'samples_GNH02', None)
        genotype = process_genomic_genotype('samples_GNH02', [], db.get_session(), True, False)

        # Haplotype gaps must not hide alleles: the assembly that feeds single_genotype and the rep
        # reports still sees every functional sequence. fake_gene splits the allele suffix off the
        # sequence label; single_genotype rejoins them later as gene + '*' + allele.
        self.assertEqual(1, len(genotype))
        row = genotype.iloc[0]
        self.assertEqual('IGHV3-20', row.gene)
        self.assertEqual('01', row.GENOTYPED_ALLELES)


class GenomicAlleleSelectionTests(GenotypeRequestFixture):
    """The allele-name parsing rules get_gene_type() applies to a sequence label."""

    def test_gene_type_of_a_sequence_label(self):
        gene_types = {'IGHV3-20*01': 'V', 'IGHJ4*NOVEL': 'J', 'IGHD3-3*02': 'D', 'IGHD3-3*:del': 'D',
                      'IGHG1*01': 'C'}
        # Derived by hand from get_gene_type(): index 3 of the label is the gene letter, and a D gene
        # needs both a dash and no underscore, or no C at all with TRD/TRB in the name.
        for label, expected in gene_types.items():
            self.assertEqual(expected, genomic.get_gene_type(label), msg=label)
