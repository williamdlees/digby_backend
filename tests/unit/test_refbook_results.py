"""Reference-book results contracts for /api/refbook (issue #33).

Every number asserted here is derived by hand from the fixtures these tests build: none of it is recorded output, and
each derivation is written down either in this docstring or in the case's own docstring so a failure points at a change
in production rather than at an unexplained expectation. Nothing mocks query or calculation logic — requests run real
Flask routes against in-memory SQLite databases built from the real model metadata, standing in for the content
providers held by the refbook modules in production. The one boundary mocked is outbound HTTP, which
tests/support.load_app() already installs.

Fixtures
--------

A provider per dataset entry owns a private engine, so no session, row or identity map leaks between cases. Each case gets
its own pair of registries and hands the originals back afterwards; see ``_open_registries()`` for why that is more than
tidiness here — under unit config both registry names are one shared empty dict, so the module globals that read them
have to be pointed at two distinct dicts or a repertoire dataset answers a genomic query. Three caches are reset per case
rather than per class, because every case re-seeds:

  * ``_species_and_loci_cache``, which holds one dict that only ``deepcopy()`` protects callers from;
  * the ``@lru_cache`` on ``_render_alignment``, keyed on ``dataset_stamp(species, locus)`` — two cases building
    different contents under the same species/locus would otherwise share one rendered alignment;
  * the ``@lru_cache`` on ``tree._tree``, which uses the same dataset stamps.

Auth passes for an anonymous client under unit config, which leaves ``JWT_USER`` and ``JWT_PASSWORD`` empty; no patch is
needed because digby_protected() reads those config values directly at request time.

The dataset most cases derive from, built by seed_shared_igh_dataset(), is one gene held by both database sides:

    repertoire  study PRJ-ALPHA, samples samples_a1 / samples_a2 / samples_b1 / samples_c1
        IGHV3-20 -> IGHV3-20*01 (novel=False)   linked to samples_a1 and samples_a2
        IGHV3-20 -> IGHV3-20*02 (novel=True)    linked to samples_b1
        IGHJ4    -> IGHJ4*NOVEL  (novel=True)   linked to samples_c1
    genomic      study PRJ-BETA, samples samples_a1 / samples_a2 / samples_c2
        IGHV3-20 -> IGHV3-20*01 (Functional)    linked to samples_a1
        IGHV3-20 -> IGHV3-20*02 (Functional)    linked to samples_a1 and samples_a2
        IGHJ4    -> IGHJ4*NOVEL  (Functional)   linked to samples_c2

AscsOverviewTests derives /ascs_overview for ASC 'IGHV3-20' with no filters from those rows, and the allele inventory is
built from rows whose gene is named exactly for that ASC — so the fixture's IGHJ4 allele never enters it. That leaves
total=2, novel=1 (only *02) and baseline=1. Carriers are a set per allele: repertoire {a1,a2} for *01 and {b1} for *02;
genomic {a1} for *01 and {a1,a2} for *02. Because those cohorts intersect the named-carrier pass runs, giving
genomic_only_counts [0, 2], vdjbase_only_counts [1, 1] and both_counts [1, 0]. Each allele's triple sums to its union
across both sides (2 for *01, 3 for *02), which is worth asserting because the buckets come from independent set arithmetic
rather than one shared pass. Per-database counts are per allele across samples rather than per database: genomic_counts
[1, 2] and vdjbase_counts [2, 1], since samples_a1 sits in both. Cohorts count every sample the dataset holds whatever the
ASC or allele carried them: airrseq 4, genomic 3, shared {samples_a1, samples_a2} = 2.

AscSeqsTests derives /asc_seqs from alleles whose sequences carry leading dots and one deletion-named allele; the
uppercasing, dot-stripping, functional filtering and skipping rules are pinned record by record below. AscUsageTests uses
dyadic denominators, which make SQLite's own float text exact: 50/200 is '0.25' and 60/80 is '0.75'. AscZygosityTests
derives each subject's allele set from the union across database sides — keyed on sample name, so one subject holding rows
in both datasets appears once — and sorts them, matching the final ``sorted()`` in the handler.

Calculation requiring numerical-tolerance approval (no tolerance is asserted here)
---------------------------------------------------------------------------------

/asc_usage reports usage as SQLite's own float text split back apart on commas. Dyadic denominators are exact under any
representation; anything else is not, and the acceptable tolerance for a 1/3 usage needs a maintainer decision. See
AscUsageTests.test_non_dyadic_fraction_is_not_pinned for the case that needs that decision.

Asymmetries pinned as reference behaviour, each needing a maintainer decision rather than something this suite should
resolve silently:

  * /asc_seqs drops deletion allele names on the AIRR-seq side only (``~Allele.name.contains('Del')``) while keeping them
    on the genomic side, so one database can exclude what the other reports. Pinned by
    AscSeqsTests.test_a_deletion_allele_is_dropped_on_the_airrseq_side_only; no merging contract is invented.

  * /asc_usage splits its two ``group_concat`` lists back apart in Python on a literal comma, so a sample name containing
    one is split into separate entries and usage numbers may end up paired with the wrong sample. Pinned by
    AscUsageTests.test_a_comma_in_a_sample_name_splits_the_result; no sanitising contract here.

  * /ascs_overview counts each side's per-allele carriers from a name query only when the two sides share a sample name.
    With one side absent there is nothing to intersect, so that pass never runs and every bucket reads zero while the
    cohort numbers still show what the database holds. Pinned by
    AscsOverviewTests.test_sources_genomic_only_leaves_every_bucket_at_zero; it follows from existing code, not an approved
    contract.

  * A project or sample parameter is resolved against each database in turn, and a side that holds none of those names has
    its filter dropped rather than narrowed to nothing. One dataset therefore sees an empty request as the full dataset,
    which makes a typo'd name look like a valid filter instead of an empty result. Pinned by
    AscsOverviewTests.test_a_sample_name_missing_from_one_database_widens_that_side and
    AscZygosityTests.test_a_project_name_missing_from_one_database_widens_that_side.

Ordering claims follow what each query actually specifies: routes whose responses are explicitly sorted assert exact
order, and routes carrying GROUP BY without ORDER BY pin membership and counts only, with row order left unstated because
no SQL contract pins it either. There is one more value in this payload that cannot be derived by hand: a 3-character
base36 token built from FNV-1a in an alignment legend label, mirrored byte-for-byte in gene-naming.ts. Its shape and
uniqueness are asserted but the token itself is not, since recomputing it here would record output rather than derive a
rule.

The route is spelled '/asc_zygousity' — that misspelling is what clients call, so it is asserted as-is.
"""

import re
import unittest
from contextlib import ExitStack
from datetime import datetime
from unittest.mock import patch

from sqlalchemy import create_engine
from sqlalchemy.orm import sessionmaker
from sqlalchemy.pool import StaticPool

from tests.support import load_app

# `load_app()` patches config and imports app, so it has to run before the modules below:
# importing api.refbook registers those routes against that app instance.
backend = load_app()

from api.genomic import genomic  # noqa: E402
from api.refbook import refbook, sunburst, tree  # noqa: E402
from api.vdjbase import vdjbase  # noqa: E402
from db.genomic_airr_model import DataPro as GenomicDataPro  # noqa: E402
from db.genomic_airr_model import Patient as GenomicPatient  # noqa: E402
from db.genomic_airr_model import Sample as GenomicSample  # noqa: E402
from db.genomic_airr_model import SeqProtocol as GenomicSeqProtocol  # noqa: E402
from db.genomic_airr_model import Study as GenomicStudy  # noqa: E402
from db.genomic_airr_model import TissuePro as GenomicTissuePro  # noqa: E402
from db.genomic_db import Base as GenomicBase  # noqa: E402
from db.genomic_db import Gene as GenomicGene  # noqa: E402
from db.genomic_db import SampleSequence as GenomicSampleSequence  # noqa: E402
from db.genomic_db import Sequence as GenomicSequence  # noqa: E402
from db.vdjbase_airr_model import DataPro, Patient, SeqProtocol, Study, TissuePro  # noqa: E402
from db.vdjbase_airr_model import Sample as VDJBaseSample  # noqa: E402
from db.vdjbase_model import Allele, AllelesSample  # noqa: E402
from db.vdjbase_model import Base as VDJBase, Gene as VDJGene  # noqa: E402

#: The species these cases register datasets under, and the loci used to split them by database side. IGK is held on one
# side only in several cases, so routes can be pointed at a species/locus pair that exists but holds rows on just one of
# them.
SPECIES = 'Human'
REPERTOIRE_LOCUS = 'IGH'
GENOMIC_ONLY_LOCUS = 'IGK'

#: Allele names used where /asc_alignment has to abbreviate them, and the pair that exercises its collision suffix. Both
# fit the model's 30-character column; both exceed NAME_LIMIT (26).
LONG_STEM_ALLELE = 'IGHV3-20*NAP_0001_ALPHA_2024'  # first underscore after the star -> stem branch
TRUNCATED_ALLELE_A = 'IGHV3-20*NAP' + 'B' * 17  # no underscore anywhere after the star -> truncated branch
TRUNCATED_ALLELE_B = 'IGHV3-20*NAP' + 'B' * 16 + 'C'  # same first NAME_LIMIT - 1 characters as A, so both truncate alike


class DatabaseStandIn:
    """Stands in for the content provider one refbook dataset entry exposes.

    One private engine owns an in-memory SQLite database built from that database's model metadata; ``session()`` hands out
    a fresh session bound to it, which is all ``dataset_session()`` and the rest of the module consume. Rows are seeded
    through one long-lived session so committed objects stay readable afterwards. ``created`` and ``description`` are set
    because ``api.vdjbase.find_datasets`` and ``api.genomic.get_genomic_datasets`` read them for every dataset in the map,
    and ``created`` is what ``dataset_stamp()`` hashes into the alignment cache key — so a case may override it per provider
    to show when a rendered alignment stops being reused.
    """

    created = datetime(2024, 1, 2)
    description = 'synthetic reference-book fixture'

    def __init__(self, base):
        # One connection is shared by every session this stand-in hands out, so rows seeded through the seeding session are
        # visible to a request's own session; without it each new connection gets its own empty in-memory database.
        self.engine = create_engine('sqlite://', poolclass=StaticPool, connect_args={'check_same_thread': False})
        self.base = base
        base.metadata.create_all(self.engine)
        self._session_factory = sessionmaker(bind=self.engine)
        self._seed_session = self._session_factory()

    @property
    def session(self):
        """A new session bound to this dataset's engine."""

        return self._session_factory()

    def seed(self, row):
        """Commit one row and return it, with ids populated."""

        self._seed_session.add(row)
        self._seed_session.commit()
        return row

    def join_ids(self, models):
        """One row each of the join models a Sample requires, keyed by table name."""

        return {model.__tablename__: self.seed(model()).id for model in models}


class RepertoireDatabase(DatabaseStandIn):
    """An AIRR-seq dataset provider; the methods below are what route-facing cases seed with."""

    def __init__(self):
        super().__init__(VDJBase)

    def study(self, name):
        """One Study row; ``study_id`` is what ProjectsApi reports as an entry's accession."""

        return self.seed(Study(study_name=name, study_id=name))

    def sample(self, study_row, name):
        """One Sample row with its own patient row, so every subject here is exactly one sample."""

        join_ids = self.join_ids((SeqProtocol, TissuePro, DataPro))
        patient_row = self.seed(Patient(patient_name=name, study_id=study_row.id))

        return self.seed(VDJBaseSample(id=None, sample_name=name, study_id=study_row.id,
                                       patient_id=patient_row.id, seq_protocol_id=join_ids['seq_protocol'],
                                       tissue_pro_id=join_ids['tissue_pro'], data_pro_id=join_ids['data_pro']))

    def gene(self, name, gene_type, pseudo=False):
        """One Gene row; ``type`` is what segment_of_type() reads and the join to Allele makes it listable."""

        return self.seed(VDJGene(name=name, type=gene_type, family=gene_type, species='Homo sapiens',
                                 pseudo_gene=pseudo))

    def allele(self, gene_row, name, novel=False, appears=1, seq=None):
        """One Allele row; ``seq`` is what /asc_seqs returns and what the alignment renders."""

        return self.seed(Allele(name=name, pipeline_name='', seq_len=str(len(seq or '')), similar='', appears=appears,
                                gene_id=gene_row.id, is_single_allele=True, low_confidence=False, novel=novel,
                                max_kdiff=0.0, seq=seq))

    def link(self, allele_row, sample_row, count=None, total_count=None):
        """Attach one repertoire allele to one repertoire sample; /asc_usage and zygosity read these."""

        return self.seed(AllelesSample(allele_id=allele_row.id, sample_id=sample_row.id, patient_id=sample_row.patient_id,
                                       hap='geno', kdiff=0.0, count=count, total_count=total_count))


class GenomicDatabase(DatabaseStandIn):
    """A genomic dataset provider; the repertoire Sample has no genotype-detection row and this one has none either."""

    def __init__(self):
        super().__init__(GenomicBase)

    def study(self, name):
        """One Study row; ``study_id`` is what ProjectsApi reports as an accession."""

        return self.seed(GenomicStudy(study_name=name, study_id=name))

    def sample(self, study_row, name):
        """One Sample row with its own patient row."""

        join_ids = self.join_ids((GenomicSeqProtocol, GenomicTissuePro, GenomicDataPro))
        patient_row = self.seed(GenomicPatient(patient_name=name, study_id=study_row.id))

        return self.seed(GenomicSample(id=None, sample_name=name, study_id=study_row.id,
                                       patient_id=patient_row.id, seq_protocol_id=join_ids['seq_protocol'],
                                       tissue_pro_id=join_ids['tissue_pro'], data_pro_id=join_ids['data_pro']))

    def gene(self, name, gene_type, pseudo=False):
        """One Gene row; the join to Sequence is what makes it listable."""

        return self.seed(GenomicGene(name=name, type=gene_type, family=gene_type, pseudo_gene=pseudo))

    def sequence(self, gene_row, name, functional='Functional', novel=False, appearances=1, seq=None,
                 gapped_seq=None):
        """One reference Sequence; only Functional and ORF rows are reported anywhere in the refbook."""

        return self.seed(GenomicSequence(name=name, imgt_name=name, type='REGION', functional=functional, novel=novel,
                                         appearances=appearances, sequence=seq, gapped_sequence=gapped_seq,
                                         gene_id=gene_row.id))

    def link(self, sample_row, sequence_row):
        """Attach one reference sequence to one genomic sample."""

        return self.seed(GenomicSampleSequence(sample_id=sample_row.id, sequence_id=sequence_row.id))


class RefbookFixture(unittest.TestCase):
    """Shared case fixture: per-case dataset registration, a Flask client and module caches reset.

    Cases register providers with ``add_repertoire_dataset()`` / ``add_genomic_dataset()``, both returning the provider so
    later lines in the same case can seed into it. Each case runs against its own pair of registries, handed back exactly as
    found afterwards; see ``_open_registries()`` for why the module globals that read them are pointed at those dicts
    per case rather than only cleared.
    """

    def setUp(self):
        """One case's registries, a Flask client and module caches reset."""

        refbook._species_and_loci_cache = None
        refbook._render_alignment.cache_clear()
        tree._tree.cache_clear()
        self.client = backend.app.test_client()
        self.patches = ExitStack()
        self._open_registries()

    def _open_registries(self):
        """Point every reader of the two registries at fresh dicts; tearDown closes them again.

        Production keeps the AIRR-seq and genomic sides apart: ``app.py`` builds one dict per study-data root, so an
        AIRR-seq provider never answers a genomic query. The unit harness cannot do that on its own, because
        ``tests.support`` patches ``study_data_db_init()`` to hand back a single shared ``{}`` for both calls and the alias
        survives into every case here — one side then reads the other's provider and asks it for tables it never built (a
        genomic query against an AIRR-seq engine fails on the missing sequence table). So cases that seed only one source
        would be silently mis-queried. Each name is patched rather than rebound because refbook, sunburst, api.vdjbase and
        api.genomic read their own ``from app import ...`` bindings. Rebinding one leaves the others unchanged.
        """

        self.repertoire_dbs = {}
        self.genomic_dbs = {}

        # Each side's registry is the same object everywhere that reads it.
        for module, attribute, registry in ((refbook, 'vdjbase_dbs', self.repertoire_dbs),
                                            (sunburst, 'vdjbase_dbs', self.repertoire_dbs),
                                            (vdjbase, 'vdjbase_dbs', self.repertoire_dbs),
                                            (refbook, 'genomic_dbs', self.genomic_dbs),
                                            (sunburst, 'genomic_dbs', self.genomic_dbs),
                                            (genomic, 'genomic_dbs', self.genomic_dbs)):
            self.patches.enter_context(patch.object(module, attribute, registry))

    def tearDown(self):
        refbook._species_and_loci_cache = None
        refbook._render_alignment.cache_clear()
        tree._tree.cache_clear()
        self.patches.close()

    def add_repertoire_dataset(self, locus=REPERTOIRE_LOCUS, species=SPECIES):
        """Register an empty AIRR-seq dataset provider under ``species`` / ``locus``.

        The locus is the positional argument because every case passes it; ``species`` is a keyword only.
        """

        database = RepertoireDatabase()
        self.repertoire_dbs.setdefault(species, {})[locus] = database
        return database

    def add_genomic_dataset(self, locus=REPERTOIRE_LOCUS, species=SPECIES):
        """Register an empty genomic dataset provider under ``species`` / ``locus``.

        The locus is the positional argument because every case passes it; ``species`` is a keyword only.
        """

        database = GenomicDatabase()
        self.genomic_dbs.setdefault(species, {})[locus] = database
        return database

    def seed_shared_igh_dataset(self):
        """Seed the dataset most cases derive from; returns (repertoire, genomic) so a case can pick one side.

        See the module docstring for the rows this builds and every value derived from them.
        """

        repertoire = self.add_repertoire_dataset()
        study_alpha = repertoire.study('PRJ-ALPHA')
        samples_a1 = repertoire.sample(study_alpha, 'samples_a1')
        samples_a2 = repertoire.sample(study_alpha, 'samples_a2')
        samples_b1 = repertoire.sample(study_alpha, 'samples_b1')
        samples_c1 = repertoire.sample(study_alpha, 'samples_c1')

        v_gene = repertoire.gene('IGHV3-20', 'IGHV')
        repertoire.link(repertoire.allele(v_gene, 'IGHV3-20*01'), samples_a1)
        repertoire.link(repertoire.allele(v_gene, 'IGHV3-20*01'), samples_a2)
        repertoire.link(repertoire.allele(v_gene, 'IGHV3-20*02', novel=True), samples_b1)

        j_gene = repertoire.gene('IGHJ4', 'IGHJ')
        repertoire.link(repertoire.allele(j_gene, 'IGHJ4*NOVEL', novel=True), samples_c1)

        genomic = self.add_genomic_dataset()
        study_beta = genomic.study('PRJ-BETA')
        genomic_a1 = genomic.sample(study_beta, 'samples_a1')
        genomic_a2 = genomic.sample(study_beta, 'samples_a2')
        genomic_c2 = genomic.sample(study_beta, 'samples_c2')

        genomic_v_gene = genomic.gene('IGHV3-20', 'IGHV')
        genomic.link(genomic_a1, genomic.sequence(genomic_v_gene, 'IGHV3-20*01'))
        genomic.link(genomic_a1, genomic.sequence(genomic_v_gene, 'IGHV3-20*02', appearances=3))
        genomic.link(genomic_a2, genomic.sequence(genomic_v_gene, 'IGHV3-20*02'))

        genomic_j_gene = genomic.gene('IGHJ4', 'IGHJ')
        genomic.link(genomic_c2, genomic.sequence(genomic_j_gene, 'IGHJ4*NOVEL', appearances=5))

        return repertoire, genomic

    def seed_genes_on_both_sides(self, repertoire, genomic, genes):
        """Seed each gene on both database sides so the inventory queries see all of them.

        ``genes`` is an iterable of ``(name, repertoire_type, genomic_type)``. One study row per side and one sample row per
        side are created up front, which is all /ascs_in_locus needs: a gene only appears when a join finds an allele or
        sequence hanging off it, so every name gets both.
        """

        repertoire_sample = repertoire.sample(repertoire.study('PRJ-ALPHA'), 'samples_a')
        genomic_sample = genomic.sample(genomic.study('PRJ-BETA'), 'samples_b')

        for name, repertoire_type, genomic_type in genes:
            repertoire_gene = repertoire.gene(name, repertoire_type)
            repertoire.link(repertoire.allele(repertoire_gene, f'{name}*01'), repertoire_sample)
            genomic_gene = genomic.gene(name, genomic_type)
            genomic.link(genomic_sample, genomic.sequence(genomic_gene, f'{name}*01'))


class SunburstTests(RefbookFixture):
    def test_hierarchy_combines_sources_and_counts_unique_alleles(self):
        """Three unique alleles occur in both sources; two are novel in AIRR-seq only."""
        self.seed_shared_igh_dataset()

        response = self.client.get('/api/refbook/sunburst/Human/IGH')

        self.assertEqual(200, response.status_code)
        result = response.get_json()
        self.assertEqual(['chain', 'gene_type', 'subgroup', 'asc', 'allele'], result['levels'])
        self.assertEqual([0, 1, 3, 5, 7], result['levelStart'])
        self.assertEqual(('IGH', -1, 2, 3, 3),
                         (result['label'][0], result['parent'][0], result['novel'][0],
                          result['nG'][0], result['nA'][0]))
        index = result['label'].index('IGHV3-20*02')
        self.assertEqual((1, 1, 1), (result['novel'][index], result['nG'][index], result['nA'][index]))
        parent = result['parent'][index]
        self.assertEqual('IGHV3-20', result['label'][parent])
        self.assertEqual('IGHV3', result['label'][result['parent'][parent]])

        response = self.client.get('/api/refbook/sunburst/Human/IGH?sources=genomic')
        self.assertEqual(200, response.status_code)
        genomic = response.get_json()
        self.assertEqual((0, 3, 0), (genomic['novel'][0], genomic['nG'][0], genomic['nA'][0]))


class AscTreeTests(RefbookFixture):
    def test_gapped_v_tree_clusters_alleles_and_reports_duplicates(self):
        """The last two alleles match; the first differs from each at one column."""
        repertoire = self.add_repertoire_dataset()
        gene = repertoire.gene('IGHV3-20', 'IGHV')
        repertoire.allele(gene, 'IGHV3-20*01', seq='AC.GT')
        repertoire.allele(gene, 'IGHV3-20*02', seq='AT.GT')
        repertoire.allele(gene, 'IGHV3-20*03', seq='AT.GT')

        response = self.client.get('/api/refbook/asc_tree/Human/IGH/IGHV3-20')

        self.assertEqual(200, response.status_code)
        self.assertEqual({
            'asc': 'IGHV3-20', 'segment': 'V', 'linkage': 'complete',
            'labels': ['IGHV3-20*01', 'IGHV3-20*02', 'IGHV3-20*03'],
            'merges': [[1, 2, 0.0, 2], [0, 3, 1.0, 3]], 'order': [0, 1, 2],
            'informative_columns': [1], 'duplicate_groups': [['IGHV3-20*02', 'IGHV3-20*03']],
            'columns': 5, 'gapped': True, 'metric': 'hamming_gapped',
        }, response.get_json())

    def test_single_j_allele_and_missing_asc(self):
        """A single four-base J allele has no merges; the absent ASC has no sequence."""
        repertoire = self.add_repertoire_dataset()
        gene = repertoire.gene('IGHJ4', 'IGHJ')
        repertoire.allele(gene, 'IGHJ4*01', seq='ACTG')

        response = self.client.get('/api/refbook/asc_tree/Human/IGH/IGHJ4')

        self.assertEqual(200, response.status_code)
        self.assertEqual({
            'asc': 'IGHJ4', 'segment': 'J', 'linkage': 'complete',
            'labels': ['IGHJ4*01'], 'merges': [], 'order': [0], 'informative_columns': [],
            'duplicate_groups': [], 'columns': 4, 'gapped': False, 'metric': 'edit',
        }, response.get_json())

        missing = self.client.get('/api/refbook/asc_tree/Human/IGH/IGHJ5')
        self.assertEqual(404, missing.status_code)
        self.assertEqual({'message': 'No sequences for IGHJ5'}, missing.get_json())


class SpeciesAndLociTests(RefbookFixture):
    """/species_and_loci: the catalogue, merged across database sides and cached as a copy."""

    def test_ordinary_catalogue_lists_both_sides(self):
        self.add_genomic_dataset(GENOMIC_ONLY_LOCUS)  # Human IGK, held on the genomic side only
        self.add_repertoire_dataset(REPERTOIRE_LOCUS)  # Human IGH, held on the AIRR-seq side only

        response = self.client.get('/api/refbook/species_and_loci')

        # 'loci' is keyed by species and holds dataset names appended per database side: genomic datasets are walked first,
        # so IGK precedes IGH within Human. check_species_locus() tests membership in exactly this list, which is what makes
        # both routes accept either locus.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'species': [SPECIES], 'loci': {SPECIES: [GENOMIC_ONLY_LOCUS, REPERTOIRE_LOCUS]}},
                         response.get_json())

    def test_locus_held_by_both_sides_appears_once(self):
        self.add_repertoire_dataset(REPERTOIRE_LOCUS)  # Human IGH on the AIRR-seq side
        self.add_genomic_dataset(REPERTOIRE_LOCUS)  # and again on the genomic side

        response = self.client.get('/api/refbook/species_and_loci')

        # One entry, not two: the membership check stops a second 'IGH' being appended to that species' list.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'species': [SPECIES], 'loci': {SPECIES: [REPERTOIRE_LOCUS]}}, response.get_json())

    def test_a_species_seen_only_on_one_side_is_still_listed(self):
        """Two species on the two database sides do not merge into one."""

        self.add_genomic_dataset(REPERTOIRE_LOCUS, species='Rhesus Macaque')
        self.add_repertoire_dataset(REPERTOIRE_LOCUS)  # Human IGH

        catalogue = self.client.get('/api/refbook/species_and_loci').get_json()

        # Genomic is walked first in the merged loop, so its species lead; both appear because membership is checked per
        # species rather than against one database.
        self.assertEqual({'species': ['Rhesus Macaque', SPECIES],
                          'loci': {'Rhesus Macaque': [REPERTOIRE_LOCUS], SPECIES: [REPERTOIRE_LOCUS]}}, catalogue)

    def test_empty_catalogue_returns_an_empty_payload_not_a_failure(self):
        response = self.client.get('/api/refbook/species_and_loci')

        # No datasets at all is an empty catalogue rather than a failure; /summary reads the same payload.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'species': [], 'loci': {}}, response.get_json())

    def test_cached_payload_is_a_copy_that_no_request_refreshes(self):
        self.add_repertoire_dataset(REPERTOIRE_LOCUS)  # Human IGH on the AIRR-seq side only
        first = self.client.get('/api/refbook/species_and_loci').get_json()
        expected = {'species': [SPECIES], 'loci': {SPECIES: [REPERTOIRE_LOCUS]}}

        # The cache holds one dict, so mutating the payload a request returned must not be able to move it.
        first['species'].append('Mouse')
        first['loci'][SPECIES].append(GENOMIC_ONLY_LOCUS)

        self.assertNotEqual(expected, first)
        self.assertEqual(expected, self.client.get('/api/refbook/species_and_loci').get_json())
        # Adding a dataset afterwards is not picked up either: the open set is fixed when the app starts.
        self.add_genomic_dataset(GENOMIC_ONLY_LOCUS)
        self.assertEqual(expected, self.client.get('/api/refbook/species_and_loci').get_json())


class ProjectsTests(RefbookFixture):
    """/projects: source selection, merging across database sides and the numeric ordering rule."""

    def ordinary_projects(self):
        """Three projects, one of which spans both sides.

            PRJ2     repertoire {samples_p2_a1, samples_p2_a2} + genomic {samples_p2_g1} -> merged
            PRJ10    repertoire only                                                     {samples_p2_b1}
            AARDVARK genomic only                                                       {samples_adv_a, samples_adv_b}

        Hand-derived: AARDVARK sorts before both P entries on the first character; within the P entries the digit run
        compares as an integer, so PRJ2 precedes PRJ10 even though plain string order inverts them.
        """

        repertoire = self.add_repertoire_dataset()
        study_prj2 = repertoire.study('PRJ2')
        repertoire.sample(study_prj2, 'samples_p2_a1')
        repertoire.sample(study_prj2, 'samples_p2_a2')
        study_prj10 = repertoire.study('PRJ10')
        repertoire.sample(study_prj10, 'samples_p2_b1')

        genomic = self.add_genomic_dataset()
        genomic.sample(genomic.study('PRJ2'), 'samples_p2_g1')
        ardvark_study = genomic.study('AARDVARK')
        genomic.sample(ardvark_study, 'samples_adv_a')
        genomic.sample(ardvark_study, 'samples_adv_b')

    def test_ordinary_projects_merge_and_sort_numerically(self):
        self.ordinary_projects()

        response = self.client.get('/api/refbook/projects/Human/IGH')
        # PRJ2 is merged, so its samples total across both sides while the split and the source list are kept as well;
        # 'airrseq' comes first because that database is read first. An accession is just the study name here.
        expected = {'projects': [
            {'name': 'AARDVARK', 'accession': 'AARDVARK', 'samples': 2, 'sources': ['genomic'],
             'by_source': {'genomic': 2}},
            {'name': 'PRJ2', 'accession': 'PRJ2', 'samples': 3, 'sources': ['airrseq', 'genomic'],
             'by_source': {'airrseq': 2, 'genomic': 1}},
            {'name': 'PRJ10', 'accession': 'PRJ10', 'samples': 1, 'sources': ['airrseq'],
             'by_source': {'airrseq': 1}}]}

        self.assertEqual(200, response.status_code)
        self.assertEqual(expected, response.get_json())
        # Ordering is part of the contract: PRJ2 before PRJ10 despite both being strings.
        self.assertEqual(['AARDVARK', 'PRJ2', 'PRJ10'], [project['name'] for project in response.get_json()['projects']])

    def test_sources_genomic_only_collapses_the_merged_entry(self):
        self.ordinary_projects()

        response = self.client.get('/api/refbook/projects/Human/IGH?sources=genomic')
        expected = {'projects': [{'name': 'AARDVARK', 'accession': 'AARDVARK', 'samples': 2, 'sources': ['genomic'],
                                  'by_source': {'genomic': 2}},
                                 {'name': 'PRJ2', 'accession': 'PRJ2', 'samples': 1, 'sources': ['genomic'],
                                  'by_source': {'genomic': 1}}]}

        self.assertEqual(200, response.status_code)
        self.assertEqual(expected, response.get_json())

    def test_sources_airrseq_only_excludes_the_genomic_side(self):
        self.ordinary_projects()

        response = self.client.get('/api/refbook/projects/Human/IGH?sources=airrseq')
        expected = {'projects': [{'name': 'PRJ2', 'accession': 'PRJ2', 'samples': 2, 'sources': ['airrseq'],
                                  'by_source': {'airrseq': 2}},
                                 {'name': 'PRJ10', 'accession': 'PRJ10', 'samples': 1, 'sources': ['airrseq'],
                                  'by_source': {'airrseq': 1}}]}

        self.assertEqual(200, response.status_code)
        self.assertEqual(expected, response.get_json())

    def test_unrecognised_or_empty_sources_widen_to_both_sides(self):
        self.ordinary_projects()

        default = self.client.get('/api/refbook/projects/Human/IGH').get_json()
        widened = self.client.get('/api/refbook/projects/Human/IGH?sources=nonsense').get_json()
        empty = self.client.get('/api/refbook/projects/Human/IGH?sources=').get_json()

        # An unrecognised value is not an error and does not narrow to nothing: it widens the request to both databases, so
        # the response matches what the default asked for.
        self.assertEqual(default, widened)
        self.assertEqual(default, empty)

    def test_empty_database_holds_no_projects(self):
        self.add_genomic_dataset(GENOMIC_ONLY_LOCUS)  # Human IGK on the genomic side, no study rows

        response = self.client.get('/api/refbook/projects/Human/IGK')

        # "Empty" is a valid result: a dataset that exists but holds no studies lists none.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'projects': []}, response.get_json())

    def test_unknown_species_returns_404(self):
        self.add_repertoire_dataset()  # Human IGH only; nothing is registered for Mouse

        response = self.client.get('/api/refbook/projects/Mouse/IGH')

        self.assertEqual(404, response.status_code)
        self.assertEqual({'message': 'Species not found'}, response.get_json())

    def test_unknown_locus_returns_404(self):
        self.add_repertoire_dataset()  # Human IGH only; IGK is held by the other database side

        response = self.client.get('/api/refbook/projects/Human/IGK')

        self.assertEqual(404, response.status_code)
        self.assertEqual({'message': 'Locus not found'}, response.get_json())


class SamplesTests(RefbookFixture):
    """/samples: the union across database sides, and what one sample present in both looks like."""

    def ordinary_samples(self):
        """A shared sample name plus one unique to each side.

            samples_a1  repertoire PRJ-ALPHA + genomic PRJ-BETA -> listed once, both sources
            samples_b1  repertoire only                          PRJ-ALPHA
            samples_c2  genomic only                             PRJ-BETA
        """

        repertoire = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side only
        study_alpha = repertoire.study('PRJ-ALPHA')
        repertoire.sample(study_alpha, 'samples_a1')  # also held genomically below, so it is listed once
        repertoire.sample(study_alpha, 'samples_b1')

        genomic = self.add_genomic_dataset()  # and on the genomic side
        study_beta = genomic.study('PRJ-BETA')
        genomic.sample(study_beta, 'samples_a1')
        genomic.sample(study_beta, 'samples_c2')

    def test_ordinary_samples_are_unioned_and_sorted_by_name(self):
        self.ordinary_samples()

        response = self.client.get('/api/refbook/samples/Human/IGH')
        expected = {'samples': [{'name': 'samples_a1', 'project': 'PRJ-ALPHA', 'sources': ['airrseq', 'genomic']},
                                {'name': 'samples_b1', 'project': 'PRJ-ALPHA', 'sources': ['airrseq']},
                                {'name': 'samples_c2', 'project': 'PRJ-BETA', 'sources': ['genomic']}]}

        self.assertEqual(200, response.status_code)
        self.assertEqual(expected, response.get_json())


class AscsInLocusTests(RefbookFixture):
    """/ascs_in_locus: the ASC inventory, its segment labels and the orphon/pseudogene exclusions."""

    def test_ordinary_locus_returns_exact_asc_list_and_segments(self):
        self.seed_genes_on_both_sides(self.add_repertoire_dataset(), self.add_genomic_dataset(), (
            ('IGHV3-20', 'IGHV', 'IGHV'), ('IGHD3-3', 'IGHD', 'IGHD'), ('IGHG1', 'IGHC', 'IGHC')))

        response = self.client.get('/api/refbook/ascs_in_locus/Human/IGH')
        expected = {'ascs': ['IGHD3-3', 'IGHG1', 'IGHV3-20'],
                    'segments': {'IGHD3-3': 'D', 'IGHG1': 'C', 'IGHV3-20': 'V'},
                    'genomic': True, 'airr_seq': True}

        self.assertEqual(200, response.status_code)
        self.assertEqual(expected, response.get_json())

    def test_gene_present_in_both_sides_uses_the_genomic_segment(self):
        self.seed_genes_on_both_sides(self.add_repertoire_dataset(), self.add_genomic_dataset(), (
            # IGHJ5 is held by both sides with disagreeing types; the genomic one wins.
            ('IGHV3-20', 'IGHV', 'IGHV'), ('IGHD3-3', 'IGHD', 'IGHD'), ('IGHG1', 'IGHC', 'IGHC'),
            ('IGHJ5', 'IGHJ', 'IGHX')))

        segments = self.client.get('/api/refbook/ascs_in_locus/Human/IGH').get_json()['segments']

        # Pinned as reference behaviour: the segment map is two dict updates in genomic-then-AIRR-seq order, so the genomic
        # gene's type wins when it disagrees. 'IGHX' carries no segment letter, hence '?'.
        self.assertEqual('?', segments['IGHJ5'])

    def test_pseudogenes_are_excluded_on_both_sides(self):
        repertoire = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side
        pseudo_gene = repertoire.gene('IGHV7-4-1', 'IGHV', pseudo=True)
        allele_row = repertoire.allele(pseudo_gene, 'IGHV7-4-1*01')
        sample_row = repertoire.sample(repertoire.study('PRJ-A'), 'samples_a')
        repertoire.link(allele_row, sample_row)

        genomic = self.add_genomic_dataset()  # and one on the genomic side
        genomic_pseudo_gene = genomic.gene('IGHV6-1', 'IGHV', pseudo=True)
        genomic_sequence = genomic.sequence(genomic_pseudo_gene, 'IGHV6-1*01')
        genomic.link(genomic.sample(genomic.study('PRJ-B'), 'samples_b'), genomic_sequence)

        response = self.client.get('/api/refbook/ascs_in_locus/Human/IGH')

        # The filter is `pseudo_gene == 0` on both sides, so neither inventory survives; an empty list rather than a
        # partial one is the honest result. Both flags still report True because both databases were read.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'ascs': [], 'segments': {}, 'genomic': True, 'airr_seq': True}, response.get_json())

    def test_orphons_are_removed_from_the_list_and_the_segments(self):
        database = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side only
        sample_row = database.sample(database.study('PRJ-A'), 'samples_a')

        for name in ('IGKV5-10', 'IGKV4-99/OR'):
            allele_row = database.allele(database.gene(name, 'IGKV'), f'{name}*01')
            database.link(allele_row, sample_row)

        response = self.client.get('/api/refbook/ascs_in_locus/Human/IGH?sources=airrseq')
        expected = {'ascs': ['IGKV5-10'], 'segments': {'IGKV5-10': 'V'}, 'genomic': False, 'airr_seq': True}

        self.assertEqual(200, response.status_code)
        self.assertEqual(expected, response.get_json())


class AscSeqsTests(RefbookFixture):
    """/asc_seqs: the sequences of one ASC, with each side's filtering rules derived record by record."""

    def seed_sequences(self):
        """One dotted allele per side, plus a non-functional genomic row and two sequenceless repertoire alleles.

            IGHV3-20*01  repertoire, seq 'acgt.acgt' -> gapped uppercased with dots kept, ungapped stripped
            IGHV3-20*02  genomic, gapped '.acgt.' / ungapped 'ACGT' -> ungapped column wins for `seq`
            IGHV3-20*NF  genomic, functional='NonFunctional' -> excluded
            IGHV3-20*NOSEQ / *NODOTS  repertoire, no sequence at all -> skipped

        Returns the repertoire provider so a case can add more to it.
        """

        repertoire = self.add_repertoire_dataset()
        study_alpha = repertoire.study('PRJ-ALPHA')
        samples_a1 = repertoire.sample(study_alpha, 'samples_a1')
        v_gene = repertoire.gene('IGHV3-20', 'IGHV')
        repertoire.link(repertoire.allele(v_gene, 'IGHV3-20*01', seq='acgt.acgt'), samples_a1)
        repertoire.link(repertoire.allele(v_gene, 'IGHV3-20*NOSEQ'), samples_a1)
        repertoire.link(repertoire.allele(v_gene, 'IGHV3-20*NODOTS', seq=''), samples_a1)

        genomic = self.add_genomic_dataset()
        study_beta = genomic.study('PRJ-BETA')
        samples_b1 = genomic.sample(study_beta, 'samples_b1')
        samples_c1 = genomic.sample(study_beta, 'samples_c1')
        genomic_v_gene = genomic.gene('IGHV3-20', 'IGHV')
        genomic.link(samples_b1, genomic.sequence(genomic_v_gene, 'IGHV3-20*02', gapped_seq='.acgt.', seq='ACGT'))
        genomic.link(samples_c1, genomic.sequence(genomic_v_gene, 'IGHV3-20*NF', functional='NonFunctional'))

        return repertoire

    def test_ordinary_sequences_are_returned_record_by_record(self):
        self.seed_sequences()

        response = self.client.get('/api/refbook/asc_seqs/Human/IGH/IGHV3-20')
        by_name = {rec['name']: rec for rec in response.get_json()['alleles']}

        # The gapped value is uppercased as stored and its dots kept; the ungapped one has its dots removed, which is what
        # receptor_utils needs to read codons. When a genomic row carries an ungapped column it wins `seq` outright.
        expected_records = {'IGHV3-20*01': {'name': 'IGHV3-20*01', 'seq_gapped': 'ACGT.ACGT', 'seq': 'ACGTACGT'},
                            'IGHV3-20*02': {'name': 'IGHV3-20*02', 'seq_gapped': '.ACGT.', 'seq': 'ACGT'}}

        self.assertEqual(200, response.status_code)
        self.assertEqual(expected_records, by_name)

    def test_nonfunctional_and_sequenceless_rows_are_skipped(self):
        self.seed_sequences()

        response = self.client.get('/api/refbook/asc_seqs/Human/IGH/IGHV3-20')

        # Two of the four seeded rows are skipped before any ordering gets a turn: one repertoire allele has no sequence
        # at all, and 'NonFunctional' is not Functional or ORF on the genomic side. Neither is invented away.
        self.assertEqual(200, response.status_code)
        self.assertCountEqual(['IGHV3-20*01', 'IGHV3-20*02'], [rec['name'] for rec in response.get_json()['alleles']])

    def test_a_deletion_allele_is_dropped_on_the_airrseq_side_only(self):
        repertoire = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side only
        del_gene = repertoire.gene('IGHD1-1', 'IGHD')
        repertoire.link(repertoire.allele(del_gene, 'IGHD1-1*Del45'),
                        repertoire.sample(repertoire.study('PRJ-A'), 'samples_a'))

        genomic = self.add_genomic_dataset()  # and one holding the same-named allele on the genomic side
        genomic_del_gene = genomic.gene('IGHD1-1', 'IGHD')
        genomic.link(genomic.sample(genomic.study('PRJ-B'), 'samples_b'),
                     genomic.sequence(genomic_del_gene, 'IGHD1-1*Del45', gapped_seq='.ATG.', seq='ATG'))

        response = self.client.get('/api/refbook/asc_seqs/Human/IGH/IGHD1-1')

        # Pinned as reference behaviour: contains('Del') is case-sensitive and sits on the AIRR-seq branch only, so the
        # repertoire allele it matches is filtered out there while the genomic side keeps its copy. The two sides disagree
        # about what an ASC holds, and no merging contract resolves that — but here the answer is one record, not two.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'alleles': [{'name': 'IGHD1-1*Del45', 'seq_gapped': '.ATG.', 'seq': 'ATG'}]},
                         response.get_json())

    def test_a_deletion_allele_with_no_sequence_on_the_genomic_side_is_dropped_too(self):
        repertoire = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side only
        del_gene = repertoire.gene('IGHD1-1', 'IGHD')
        repertoire.link(repertoire.allele(del_gene, 'IGHD1-1*Del45'),
                        repertoire.sample(repertoire.study('PRJ-A'), 'samples_a'))

        genomic = self.add_genomic_dataset()  # one holding the same-named allele but with no gapped column at all
        genomic_del_gene = genomic.gene('IGHD1-1', 'IGHD')
        genomic.link(genomic.sample(genomic.study('PRJ-B'), 'samples_b'),
                     genomic.sequence(genomic_del_gene, 'IGHD1-1*Del45'))

        response = self.client.get('/api/refbook/asc_seqs/Human/IGH/IGHD1-1')

        # The name filter removes it from the repertoire side and `not gapped` removes it from the genomic side, so an ASC
        # that holds nothing reports no alleles at all rather than one side's copy.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'alleles': []}, response.get_json())

    def test_allele_filter_returns_only_the_requested_names(self):
        repertoire = self.seed_sequences()  # Human IGH on the AIRR-seq side, plus its genomic partner
        for name in ('IGHV3-20*03', 'IGHV3-20*04'):
            v_gene = repertoire.gene(name, 'IGHV')
            sample_row = repertoire.sample(repertoire.study('PRJ-C'), f'samples_{name[-1]}')
            repertoire.link(repertoire.allele(v_gene, name), sample_row)

        filtered = self.client.get('/api/refbook/asc_seqs/Human/IGH/IGHV3-20?alleles=IGHV3-20*01')
        unknown = self.client.get('/api/refbook/asc_seqs/Human/IGH/IGHV3-20?alleles=NOPE')

        # The filter is a membership test on names already collected, so an unknown name drops everything; keep_reference
        # only applies to the alignment route, which is why no reference allele comes back here.
        self.assertEqual(200, filtered.status_code)
        self.assertEqual({'alleles': [{'name': 'IGHV3-20*01', 'seq_gapped': 'ACGT.ACGT', 'seq': 'ACGTACGT'}]},
                         filtered.get_json())
        self.assertEqual(200, unknown.status_code)
        self.assertEqual({'alleles': []}, unknown.get_json())

    def test_unknown_asc_is_an_empty_list_not_a_404(self):
        repertoire = self.seed_sequences()  # Human IGH on the AIRR-seq side only, nothing under this ASC
        for name in ('IGHD1-1', 'IGHD2-2'):
            gene_row = repertoire.gene(name, 'IGHD')
            repertoire.link(repertoire.allele(gene_row, f'{name}*01'),
                            repertoire.sample(repertoire.study('PRJ-C'), f'samples_{name}'))

        response = self.client.get('/api/refbook/asc_seqs/Human/IGH/IGHV9-9')

        # The species/locus pair is valid, so this reports an empty list; /asc_alignment 404s on the same input.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'alleles': []}, response.get_json())


class AscUsageTests(RefbookFixture):
    """/asc_usage: per-allele usage fractions, computed as SQLite float text over a per-sample denominator."""

    def ordinary_usage(self):
        """Two alleles, one link each, both with dyadic totals — so the fractions are exact in any representation.

            IGHV3-20*01  samples_u1  count=50 of total_count=200 -> 0.25
            IGHV3-20*02  samples_u2  count=60 of total_count=80  -> 0.75

        Each allele hangs off exactly one sample, which removes any dependency on the order func.group_concat walks its rows
        in; the denominator is that sample's own SUM(total_count) and nothing else.
        """

        database = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side only
        study_row = database.study('PRJ-U')
        v_gene = database.gene('IGHV3-20', 'IGHV')
        samples_u1 = database.sample(study_row, 'samples_u1')
        samples_u2 = database.sample(study_row, 'samples_u2')

        database.link(database.allele(v_gene, 'IGHV3-20*01'), samples_u1, count=50, total_count=200)
        database.link(database.allele(v_gene, 'IGHV3-20*02'), samples_u2, count=60, total_count=80)
        return database

    def test_ordinary_usage_fractions_are_dyadic_and_exact(self):
        self.ordinary_usage()

        response = self.client.get('/api/refbook/asc_usage/Human/IGH/IGHV3-20')
        by_name = {allele['name']: allele for allele in response.get_json()['alleles']}

        # Usage is the float text SQLite itself produced for 50/200 and 60/80, split back on commas into a list; both are
        # dyadic, so that representation is exact under any of them. Allele order is GROUP BY order and is left unstated —
        # membership and content are what the contract pins.
        expected = {'IGHV3-20*01': {'name': 'IGHV3-20*01', 'usage': ['0.25'], 'samples': ['samples_u1']},
                    'IGHV3-20*02': {'name': 'IGHV3-20*02', 'usage': ['0.75'], 'samples': ['samples_u2']}}

        self.assertEqual(200, response.status_code)
        self.assertEqual(expected, by_name)

    def test_zero_denominator_is_reported_as_zero_not_missing(self):
        database = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side only
        study_row = database.study('PRJ-U')
        v_gene = database.gene('IGHV3-20', 'IGHV')
        samples_u1 = database.sample(study_row, 'samples_u1')

        database.link(database.allele(v_gene, 'IGHV3-20*01'), samples_u1, count=5, total_count=0)

        response = self.client.get('/api/refbook/asc_usage/Human/IGH/IGHV3-20')

        # nullif() turns the 0.0 denominator into NULL, the division into NULL and coalesce() back to '0.0' — so an allele
        # with no recorded total reports zero usage rather than disappearing or failing.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'alleles': [{'name': 'IGHV3-20*01', 'usage': ['0.0'], 'samples': ['samples_u1']}]},
                         response.get_json())

    def test_a_null_count_link_is_excluded_entirely(self):
        database = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side only
        study_row = database.study('PRJ-U')
        v_gene = database.gene('IGHV3-20', 'IGHV')
        samples_u1 = database.sample(study_row, 'samples_u1')
        samples_u2 = database.sample(study_row, 'samples_u2')

        database.link(database.allele(v_gene, 'IGHV3-20*01'), samples_u1, count=10, total_count=50)
        database.link(database.allele(v_gene, 'IGHV3-20*02'), samples_u2, count=None, total_count=50)

        response = self.client.get('/api/refbook/asc_usage/Human/IGH/IGHV3-20')

        # `count.isnot(None)` is applied before grouping, so a link recorded without counts contributes no allele at all —
        # not an entry with empty usage. samples_u2's own denominator stays out of it because the totals subquery keys on
        # (patient_id, sample_id), and samples_u1's fraction is 10/50 = 0.2 regardless.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'alleles': [{'name': 'IGHV3-20*01', 'usage': ['0.2'], 'samples': ['samples_u1']}]},
                         response.get_json())

    def test_non_dyadic_fraction_is_not_pinned(self):
        database = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side only
        study_row = database.study('PRJ-U')
        v_gene = database.gene('IGHV3-20', 'IGHV')
        samples_u1 = database.sample(study_row, 'samples_u1')

        database.link(database.allele(v_gene, 'IGHV3-20*01'), samples_u1, count=1, total_count=3)

        response = self.client.get('/api/refbook/asc_usage/Human/IGH/IGHV3-20')
        recs = response.get_json()['alleles']

        # 1/3 is not dyadic, so the published text depends on how SQLite renders that float and may change once Python 3.14
        # alters float repr. Needs a maintainer decision before migration; this case only pins that the allele and its
        # sample are reported at all, and does not assert the number itself. See the module docstring.
        self.assertEqual(200, response.status_code)
        self.assertEqual(1, len(recs))
        self.assertEqual(['IGHV3-20*01'], [rec['name'] for rec in recs])
        self.assertEqual(['samples_u1'], recs[0]['samples'])
        self.assertEqual(1, len(recs[0]['usage']))

    def test_a_comma_in_a_sample_name_splits_the_result(self):
        database = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side only
        study_row = database.study('PRJ-U')
        v_gene = database.gene('IGHV3-20', 'IGHV')
        samples_u1 = database.sample(study_row, 'samples_u1')

        shared_allele = database.allele(v_gene, 'IGHV3-20*01')
        comma_sample = database.sample(study_row, 'samples_comma,A')

        database.link(shared_allele, samples_u1, count=4, total_count=8)
        database.link(shared_allele, comma_sample, count=6, total_count=8)

        response = self.client.get('/api/refbook/asc_usage/Human/IGH/IGHV3-20')
        recs = response.get_json()['alleles']

        # Pinned as reference behaviour: both list columns are group_concat'd with a comma separator and split back in Python,
        # so the stored name 'samples_comma,A' comes apart into two entries while usage keeps its two — the lists then no
        # longer line up positionally. A real sample-name hygiene gap, not an approved contract.
        self.assertEqual(200, response.status_code)
        self.assertEqual(1, len(recs))
        self.assertEqual(['A', 'samples_comma', 'samples_u1'], sorted(recs[0]['samples']))
        self.assertEqual(2, len(recs[0]['usage']))

    def test_allele_and_sample_filters_narrow_the_response(self):
        database = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side only
        study_row = database.study('PRJ-U')
        v_gene = database.gene('IGHV3-20', 'IGHV')
        samples_u1 = database.sample(study_row, 'samples_u1')
        samples_u2 = database.sample(study_row, 'samples_u2')

        database.link(database.allele(v_gene, 'IGHV3-20*01'), samples_u1, count=1, total_count=4)
        database.link(database.allele(v_gene, 'IGHV3-20*02'), samples_u2, count=1, total_count=2)

        by_allele = self.client.get('/api/refbook/asc_usage/Human/IGH/IGHV3-20?alleles=IGHV3-20*02').get_json()
        by_sample = self.client.get('/api/refbook/asc_usage/Human/IGH/IGHV3-20?samples=samples_u1').get_json()

        # The allele filter is a membership test on the joined gene name applied before grouping; the sample filter narrows
        # rows by name. An allele left with no surviving link produces no entry rather than an empty one.
        self.assertEqual({'alleles': [{'name': 'IGHV3-20*02', 'usage': ['0.5'], 'samples': ['samples_u2']}]}, by_allele)
        self.assertEqual({'alleles': [{'name': 'IGHV3-20*01', 'usage': ['0.25'], 'samples': ['samples_u1']}]}, by_sample)

    def test_unknown_asc_is_an_empty_list_not_a_404(self):
        database = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side only, under another ASC
        study_row = database.study('PRJ-U')
        sample_row = database.sample(study_row, 'samples_u1')

        gene_row = database.gene('IGHD1-1', 'IGHD')
        allele_row = database.allele(gene_row, 'IGHD1-1*01')

        database.link(allele_row, sample_row, count=5, total_count=20)

        response = self.client.get('/api/refbook/asc_usage/Human/IGH/IGHV9-9')

        # The species/locus pair is valid; a gene with no rows here yields no allele rather than a failure.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'alleles': []}, response.get_json())


class AscsOverviewTests(RefbookFixture):
    """/ascs_overview: the headline component payload, derived set by set from seed_shared_igh_dataset()."""

    def test_ordinary_overview_counts_and_buckets_by_hand(self):
        self.seed_shared_igh_dataset()  # Human IGH on both sides, per the module docstring

        response = self.client.get('/api/refbook/ascs_overview/Human/IGH/IGHV3-20')

        # The inventory is built from rows whose gene is named exactly for this ASC, so the fixture's single IGHJ4 allele
        # never lands here; total, novel and baseline follow from *01 and *02 alone.
        #
        # Both sides hold samples_a1 and samples_a2 under those names, so the cohorts intersect and pass two takes the named
        # carrier path. Repertoire carriers: *01 -> {a1,a2}, *02 -> {b1}. Genomic carriers: *01 -> {a1}, *02 -> {a1,a2}.
        expected = {'total': 2, 'novel': 1, 'baseline': 1,
                    'alleles': ['IGHV3-20*01', 'IGHV3-20*02'],
                    # |genomic - repertoire| and the other way round: *01 is only ever held in samples_a1 genomically, so it
                    # sits entirely inside the repertoire bucket's complement; *02 is held in {b1} there but not here.
                    'genomic_only_counts': [0, 2], 'vdjbase_only_counts': [1, 1], 'both_counts': [1, 0],
                    'genomic_counts': [1, 2], 'vdjbase_counts': [2, 1],
                    'scoped': {'genomic': False, 'airrseq': False},
                    'cohort': {'genomic': 3, 'airrseq': 4, 'shared': 2}}

        self.assertEqual(200, response.status_code)
        self.assertEqual(expected, response.get_json())

    def test_each_allele_bucket_triple_sums_to_the_union_size(self):
        self.seed_shared_igh_dataset()  # Human IGH on both sides, per the module docstring

        response = self.client.get('/api/refbook/ascs_overview/Human/IGH/IGHV3-20')
        payload = response.get_json()

        # The buckets are three independent set operations rather than one partition pass, so each triple has to add back up
        # to that allele's union across both sides: {a1,a2} for *01 and {b1} U {a1,a2} for *02. Nothing is required to put
        # *01 in exactly one bucket — it is held by both sides in different samples, so all three lists carry a share of it.
        expected_union_sizes = {'IGHV3-20*01': 2, 'IGHV3-20*02': 3}

        self.assertEqual(200, response.status_code)
        for index, allele in enumerate(payload['alleles']):
            triple = (payload['genomic_only_counts'][index], payload['vdjbase_only_counts'][index],
                      payload['both_counts'][index])
            self.assertEqual(sum(triple), expected_union_sizes[allele], allele)

    def test_sources_genomic_only_leaves_every_bucket_at_zero(self):
        self.seed_shared_igh_dataset()  # Human IGH on both sides, per the module docstring

        response = self.client.get('/api/refbook/ascs_overview/Human/IGH/IGHV3-20?sources=genomic')
        payload = response.get_json()

        # Pinned as reference behaviour. With no AIRR-seq session there is nothing to intersect, so the name pass never runs
        # and every vdjbase count reads zero — but not only those: the bucket lists all read `carriers_*`, which are only
        # filled by that pass, so *every* bucket collapses to zero while genomic_counts still reports [1, 2]. A single-source
        # request therefore loses the per-sample breakdown entirely and takes novelty from the genomic column alone, which is
        # why novel reads 0 here against 1 in the both-sides case. That gap is what a maintainer has to decide about before
        # this payload can be described as one source of truth.
        self.assertEqual(200, response.status_code)
        self.assertEqual(2, payload['total'])
        self.assertEqual(0, payload['novel'])
        self.assertEqual([1, 2], payload['genomic_counts'])
        self.assertEqual([0, 0], payload['vdjbase_counts'])
        for key in ('genomic_only_counts', 'vdjbase_only_counts', 'both_counts'):
            self.assertEqual([0, 0], payload[key], key)

    def test_sources_airrseq_only_leaves_every_bucket_at_zero(self):
        self.seed_shared_igh_dataset()  # Human IGH on both sides, per the module docstring

        response = self.client.get('/api/refbook/ascs_overview/Human/IGH/IGHV3-20?sources=airrseq')
        payload = response.get_json()

        # Same rule as the genomic-only case running the other way round: no shared cohort means no name pass, so every
        # bucket reads zero and the genomic counts collapse while the AIRR-seq totals stay. The novelty split is unaffected
        # here because this side's column carries it.
        self.assertEqual(200, response.status_code)
        self.assertEqual([2, 1], payload['vdjbase_counts'])
        self.assertEqual([0, 0], payload['genomic_counts'])
        for key in ('genomic_only_counts', 'vdjbase_only_counts', 'both_counts'):
            self.assertEqual([0, 0], payload[key], key)
        self.assertEqual({'genomic': 0, 'airrseq': 4, 'shared': 0}, payload['cohort'])

    def test_allele_filter_applies_before_the_totals(self):
        self.seed_shared_igh_dataset()  # Human IGH on both sides, per the module docstring

        response = self.client.get('/api/refbook/ascs_overview/Human/IGH/IGHV3-20?alleles=IGHV3-20*02')
        payload = response.get_json()

        # The filter is a membership test on names already collected, so it runs before anything is counted: only *02
        # survives the payload. Its buckets follow from {b1} genomically absent and {a1,a2} genomically present against
        # samples_b1 in the repertoire. The cohort numbers are untouched because they count every sample the dataset holds
        # regardless of which allele carried them, and `scoped` still says neither side was narrowed by project or name.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'total': 1, 'novel': 1, 'baseline': 0, 'alleles': ['IGHV3-20*02'],
                          'genomic_only_counts': [2], 'vdjbase_only_counts': [1], 'both_counts': [0],
                          'genomic_counts': [2], 'vdjbase_counts': [1],
                          'scoped': {'genomic': False, 'airrseq': False},
                          'cohort': {'genomic': 3, 'airrseq': 4, 'shared': 2}}, payload)

    def test_an_allele_outside_the_requested_asc_is_filtered_away(self):
        self.seed_shared_igh_dataset()  # Human IGH on both sides; the fixture's IGHJ4 allele belongs to another gene

        response = self.client.get('/api/refbook/ascs_overview/Human/IGH/IGHV3-20?alleles=IGHJ4*NOVEL')
        payload = response.get_json()

        # The inventory for this ASC never contained that name, so the filter empties it and every list follows. Cohort and
        # `scoped` are built before the filter runs and stay as they were for the unfiltered request.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'total': 0, 'novel': 0, 'baseline': 0, 'alleles': [],
                          'genomic_only_counts': [], 'vdjbase_only_counts': [], 'both_counts': [],
                          'genomic_counts': [], 'vdjbase_counts': [],
                          'scoped': {'genomic': False, 'airrseq': False},
                          'cohort': {'genomic': 3, 'airrseq': 4, 'shared': 2}}, payload)

    def test_unknown_allele_name_yields_empty_counts_not_a_failure(self):
        self.seed_shared_igh_dataset()  # Human IGH on both sides, per the module docstring

        response = self.client.get('/api/refbook/ascs_overview/Human/IGH/IGHV3-20?alleles=NOPE')
        payload = response.get_json()

        # No allele matches, so every list is empty while the scalar totals report zero rather than erroring. The cohort
        # numbers are unaffected because they never pass through the allele filter.
        self.assertEqual(200, response.status_code)
        for key in ('genomic_only_counts', 'vdjbase_only_counts', 'both_counts', 'genomic_counts', 'vdjbase_counts'):
            self.assertEqual([], payload[key], key)
        self.assertEqual({'total': 0, 'novel': 0, 'baseline': 0},
                         {key: payload[key] for key in ('total', 'novel', 'baseline')})
        self.assertEqual([], payload['alleles'])
        self.assertEqual({'genomic': False, 'airrseq': False}, payload['scoped'])
        self.assertEqual({'genomic': 3, 'airrseq': 4, 'shared': 2}, payload['cohort'])

    def test_sample_filter_scopes_each_side_and_marks_it_scoped(self):
        self.seed_shared_igh_dataset()  # Human IGH on both sides, per the module docstring

        base_url = '/api/refbook/ascs_overview/Human/IGH/IGHV3-20'
        shared_response = self.client.get(f'{base_url}?samples=samples_a1,samples_a2')
        payload = shared_response.get_json()
        repertoire_only = self.client.get(f'{base_url}?samples=samples_c1')
        repertoire_only_payload = repertoire_only.get_json()

        # The sample parameter narrows the cohort and carrier queries only — the allele inventory is built above that with
        # no filter, so total, novel and baseline still describe the whole dataset. Both sides hold samples_a1 and
        # samples_a2, so each cohort shrinks to those two names and they intersect; because they do, pass two takes the named
        # carrier path and every bucket is a real set difference.
        self.assertEqual(200, shared_response.status_code)
        self.assertEqual({'genomic': True, 'airrseq': True}, payload['scoped'])  # each side matched a requested name
        self.assertEqual({'genomic': 2, 'airrseq': 2, 'shared': 2}, payload['cohort'])
        self.assertEqual([0, 2], payload['genomic_only_counts'])
        self.assertEqual([1, 0], payload['vdjbase_only_counts'])
        self.assertEqual([1, 0], payload['both_counts'])
        self.assertEqual([1, 2], payload['genomic_counts'])  # *01 in samples_a1, *02 in both named samples
        self.assertEqual([2, 0], payload['vdjbase_counts'])  # *01 in the two named samples, *02 not among them

        # samples_c1 is a repertoire-only name here: `applicable()` finds nothing for it genomically, and _filter_samples()
        # then drops that side's filter entirely, so the genomic cohort stays at all three of its sample names and the
        # genomic counts stay whole — see test_a_sample_name_missing_from_one_database_widens_that_side for the rule itself.
        # The AIRR-seq side is genuinely narrowed to samples_c1, which carries no IGHV3-20 allele.
        self.assertEqual(200, repertoire_only.status_code)
        self.assertEqual({'genomic': False, 'airrseq': True}, repertoire_only_payload['scoped'])
        self.assertEqual({'genomic': 3, 'airrseq': 1, 'shared': 0}, repertoire_only_payload['cohort'])
        self.assertEqual([1, 2], repertoire_only_payload['genomic_counts'])
        self.assertEqual([0, 0], repertoire_only_payload['vdjbase_counts'])

    def test_a_sample_name_missing_from_one_database_widens_that_side(self):
        self.seed_shared_igh_dataset()  # Human IGH on both sides; samples_nope exists in neither dataset

        response = self.client.get('/api/refbook/ascs_overview/Human/IGH/IGHV3-20?samples=NOPE')
        payload = response.get_json()

        # Pinned as reference behaviour, and a defect worth a decision: `applicable()` resolves the requested names against
        # each database separately, and _filter_samples() narrows only when the resolved list is non-empty. A name that is
        # missing from one side therefore removes that side's filter rather than its rows — here a request for one sample
        # that does not exist returns the whole dataset instead of an empty view. `scoped` still records False for both
        # sides, so nothing in the payload says the filter was ignored.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'genomic': False, 'airrseq': False}, payload['scoped'])
        self.assertEqual({'genomic': 3, 'airrseq': 4, 'shared': 2}, payload['cohort'])
        self.assertEqual(2, payload['total'])
        self.assertEqual(['IGHV3-20*01', 'IGHV3-20*02'], payload['alleles'])
        self.assertEqual([1, 2], payload['genomic_counts'])
        self.assertEqual([2, 1], payload['vdjbase_counts'])

    def test_unknown_species_and_locus_returns_404(self):
        self.seed_shared_igh_dataset()  # Human IGH on both sides, nothing for IGK or Mouse

        species_response = self.client.get('/api/refbook/ascs_overview/Mouse/IGH/IGHV3-20')
        locus_response = self.client.get('/api/refbook/ascs_overview/Human/IGK/IGHV3-20')

        self.assertEqual(404, species_response.status_code)
        self.assertEqual({'message': 'Species not found'}, species_response.get_json())
        self.assertEqual(404, locus_response.status_code)
        self.assertEqual({'message': 'Locus not found'}, locus_response.get_json())


class AscZygosityTests(RefbookFixture):
    """/asc_zygousity: each subject's ASC allele set, unioned across database sides and sorted."""

    def ordinary_zygosity(self):
        """One gene with four alleles spread over three subjects across two database sides.

            samples_a  repertoire IGHV3-20*01, *02, *03   +   genomic IGHV3-20*01 -> {01, 02, 03}
            samples_b  repertoire IGHV3-20*02                                            -> {02}
            samples_c  genomic    IGHV3-20*04                                           -> {04}

        The genomic side also holds a NonFunctional sequence for *05, which the functional filter must drop. The key is the
        sample name rather than the id, so one subject holding rows in both datasets appears once with the union of its sets.
        """

        repertoire = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side only
        study_alpha = repertoire.study('PRJ-A')
        samples_a = repertoire.sample(study_alpha, 'samples_a')
        samples_b = repertoire.sample(study_alpha, 'samples_b')

        v_gene = repertoire.gene('IGHV3-20', 'IGHV')
        for allele_name in ('IGHV3-20*01', 'IGHV3-20*02', 'IGHV3-20*03'):
            repertoire.link(repertoire.allele(v_gene, allele_name), samples_a)
        repertoire.link(repertoire.allele(v_gene, 'IGHV3-20*02'), samples_b)

        genomic = self.add_genomic_dataset()  # and one on the genomic side
        study_beta = genomic.study('PRJ-B')
        genomic_samples_a = genomic.sample(study_beta, 'samples_a')  # same name: the subject is one row here
        genomic_samples_c = genomic.sample(study_beta, 'samples_c')

        genomic_v_gene = genomic.gene('IGHV3-20', 'IGHV')
        genomic.link(genomic_samples_a, genomic.sequence(genomic_v_gene, 'IGHV3-20*01'))
        genomic.link(genomic_samples_c, genomic.sequence(genomic_v_gene, 'IGHV3-20*04'))
        nonfunctional_sequence = genomic.sequence(genomic_v_gene, 'IGHV3-20*05', functional='NonFunctional')
        genomic.link(genomic_samples_c, nonfunctional_sequence)

        return repertoire, genomic

    def test_ordinary_zygosity_unions_both_sides_per_subject(self):
        self.ordinary_zygosity()

        response = self.client.get('/api/refbook/asc_zygousity/Human/IGH/IGHV3-20')
        expected = {'samples': [
            {'name': 'samples_a', 'sets': ['IGHV3-20*01', 'IGHV3-20*02', 'IGHV3-20*03']},
            {'name': 'samples_b', 'sets': ['IGHV3-20*02']},
            {'name': 'samples_c', 'sets': ['IGHV3-20*04']}]}

        self.assertEqual(200, response.status_code)
        self.assertEqual(expected, response.get_json())

    def test_a_nonfunctional_genomic_sequence_is_excluded(self):
        self.ordinary_zygosity()  # samples_c holds *04 and the non-functional *05

        response = self.client.get('/api/refbook/asc_zygousity/Human/IGH/IGHV3-20')

        # The functional filter on this side is `Functional or ORF`, so *05 never reaches the union: samples_c reports
        # exactly one allele, and no subject anywhere in this payload names it. No sample parameter is needed to see that,
        # which keeps the widening rule explained elsewhere out of the way here.
        self.assertEqual(200, response.status_code)
        rows = {row['name']: row['sets'] for row in response.get_json()['samples']}
        self.assertEqual({'samples_a': ['IGHV3-20*01', 'IGHV3-20*02', 'IGHV3-20*03'], 'samples_b': ['IGHV3-20*02'],
                          'samples_c': ['IGHV3-20*04']}, rows)

    def test_allele_filter_restricts_and_drops_subjects_with_nothing_left(self):
        self.ordinary_zygosity()

        base_url = '/api/refbook/asc_zygousity/Human/IGH/IGHV3-20'
        restricted_response = self.client.get(f'{base_url}?alleles=IGHV3-20*04')
        shared_only_response = self.client.get(f'{base_url}?alleles=IGHV3-20*01,IGHV3-20*02')

        # A carriers subquery picks samples per database first; the intersection with the requested set is then taken and any
        # subject left empty is dropped. *04 is held only genomically, so the repertoire side has no carriers at all and its
        # subjects go. Restricting to *01 and *02 leaves samples_a holding both and samples_b holding one; samples_c holds
        # neither, so it disappears even though the unfiltered payload reports it.
        self.assertEqual(200, restricted_response.status_code)
        self.assertEqual({'samples': [{'name': 'samples_c', 'sets': ['IGHV3-20*04']}]}, restricted_response.get_json())
        self.assertEqual(200, shared_only_response.status_code)
        self.assertEqual([{'name': 'samples_a', 'sets': ['IGHV3-20*01', 'IGHV3-20*02']},
                          {'name': 'samples_b', 'sets': ['IGHV3-20*02']}], shared_only_response.get_json()['samples'])

    def test_projects_filter_widens_the_side_that_holds_none_of_them(self):
        self.ordinary_zygosity()  # the repertoire's rows are all PRJ-A, the genomic ones are all PRJ-B

        by_project = self.client.get('/api/refbook/asc_zygousity/Human/IGH/IGHV3-20?projects=PRJ-A')

        # Pinned as reference behaviour, matching /ascs_overview: `applicable()` resolves PRJ-A against each database in turn
        # and drops a side's filter when that database holds no such row. So samples_c survives the projects filter rather
        # than being excluded by it — the request narrows one side only and silently widens the other.
        self.assertEqual(200, by_project.status_code)
        rows = {row['name']: row['sets'] for row in by_project.get_json()['samples']}
        self.assertEqual({'samples_a': ['IGHV3-20*01', 'IGHV3-20*02', 'IGHV3-20*03'],
                          'samples_b': ['IGHV3-20*02'],
                          'samples_c': ['IGHV3-20*04']}, rows)

    def test_a_project_name_missing_from_one_database_widens_that_side(self):
        self.ordinary_zygosity()  # no dataset in the fixture holds PRJ-C

        response = self.client.get('/api/refbook/asc_zygousity/Human/IGH/IGHV3-20?projects=PRJ-C')
        rows = {row['name']: row['sets'] for row in response.get_json()['samples']}

        # The same rule one step further: asking for a project that exists nowhere still returns the whole dataset. This is
        # what /asc_usage would do too, because it narrows through the identical sample_filter() helper on its single
        # AIRR-seq query, and it means a typo'd project parameter looks like a valid filter instead of an empty result.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'samples_a': ['IGHV3-20*01', 'IGHV3-20*02', 'IGHV3-20*03'],
                          'samples_b': ['IGHV3-20*02'],
                          'samples_c': ['IGHV3-20*04']}, rows)

    def test_unknown_asc_is_an_empty_list_not_a_404(self):
        database = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side only, under another ASC
        sample_row = database.sample(database.study('PRJ-A'), 'samples_a')

        database.link(database.allele(database.gene('IGHD1-1', 'IGHD'), 'IGHD1-1*01'), sample_row)

        response = self.client.get('/api/refbook/asc_zygousity/Human/IGH/IGHV9-9')

        # Same boundary as /asc_seqs and /asc_usage: the species/locus pair is valid, so an empty list is reported.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'samples': []}, response.get_json())


class AscAlignmentTests(RefbookFixture):
    """/asc_alignment: the rendered text, codon-wrap clamping and the refusals."""

    #: Thirty nucleotides each so a rendered row comes out evenly wrapped; the rows exist because collect_asc_sequences()
    #: drops any allele whose stored sequence is falsy before alignment ever sees it. Their contents are not asserted.
    V_SEQUENCES = {name: seq for name, seq in (
        ('IGHV3-20*01', 'ACGTAGCATGCCGTTAGCATGCCGTAGCTAA'),
        ('IGHV3-20*02', 'ACGTAGCATGCCGTCAGCATGCCGTAGCTAA'),
        ('IGHV3-20*03', 'ACGTAGCAGCCGTAGCATGCCGTAGCTAA'))}

    def short_name_ighv_dataset(self):
        """One ASC under Human IGH with three alleles, all named short enough to be reported verbatim.

            samples_a -> IGHV3-20*01, IGHV3-20*03 ; samples_b -> IGHV3-20*02

        Every name stays under NAME_LIMIT (26), so abbreviate_names() leaves them alone and no legend entry exists — which is
        what makes the rendered row labels assertable as exact allele names. 'IGHV3-20*01' also sorts first, which is what
        min(recs) picks when a reference allele has to be added back. Nothing is registered on the genomic side, so the only
        session collect_asc_sequences() opens here is this one.
        """

        database = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side only
        study_row = database.study('PRJ-A')
        samples_a = database.sample(study_row, 'samples_a')
        samples_b = database.sample(study_row, 'samples_b')

        v_gene = database.gene('IGHV3-20', 'IGHV')
        for allele_name in ('IGHV3-20*01', 'IGHV3-20*03'):
            database.link(database.allele(v_gene, allele_name, seq=self.V_SEQUENCES[allele_name]), samples_a)
        database.link(database.allele(v_gene, 'IGHV3-20*02', seq=self.V_SEQUENCES['IGHV3-20*02']), samples_b)
        return database

    def rendered_rows(self, alignment):
        """The label column of a rendered alignment: the first word of every left-hand row.

        Every allele occupies one row starting at column zero; header lines and gaps are indented, so this splits each
        rendered allele's name out without depending on the padding width or the wrap setting.
        """

        return {line.split()[0] for line in alignment.split('\n') if line and not line.startswith(' ')
                and line[0].isalpha()}

    def test_ordinary_alignment_payload_contract(self):
        self.short_name_ighv_dataset()  # Human IGH on the AIRR-seq side only, three short-named alleles

        response = self.client.get('/api/refbook/asc_alignment/Human/IGH/IGHV3-20')
        payload = response.get_json()

        self.assertEqual(200, response.status_code)
        self.assertEqual({'asc', 'segment', 'codon_wrap', 'alignment', 'legend'}, set(payload))
        self.assertEqual('IGHV3-20', payload['asc'])
        self.assertEqual('V', payload['segment'])  # read off the ASC name, not the stored gene type
        self.assertEqual(20, payload['codon_wrap'])
        self.assertEqual({}, payload['legend'])  # no abbreviation happened, so nothing is worth listing
        self.assertTrue(payload['alignment'])
        self.assertEqual({'IGHV3-20*01', 'IGHV3-20*02', 'IGHV3-20*03'}, self.rendered_rows(payload['alignment']))

    def test_codon_wrap_is_clamped_into_the_five_to_sixty_range(self):
        self.short_name_ighv_dataset()  # Human IGH on the AIRR-seq side only, three short-named alleles

        base_url = '/api/refbook/asc_alignment/Human/IGH/IGHV3-20'
        rendered = [self.client.get(f'{base_url}{query}').get_json()['codon_wrap']
                    for query in ('', '?wrap=1', '?wrap=-30', '?wrap=999')]

        # max(5, min(60, ...)): below five clamps up, above sixty clamps down, and an absent parameter stays at 20. A negative
        # wrap is not an error either — it simply cannot lower the floor.
        self.assertEqual([20, 5, 5, 60], rendered)

    def test_a_constant_gene_is_refused_with_400(self):
        database = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side only
        study_row = database.study('PRJ-A')
        sample_row = database.sample(study_row, 'samples_a')
        c_gene = database.gene('IGHG1', 'IGHC')
        database.link(database.allele(c_gene, 'IGHG1*01'), sample_row)

        response = self.client.get('/api/refbook/asc_alignment/Human/IGH/IGHG1')

        # segment_of() reads the segment letter out of a name and an IGHC-style name carries no V/D/J one, so receptor_utils
        # would be asked to read codons against a frame this cannot provide. Refused before any rendering is attempted.
        self.assertEqual(400, response.status_code)
        self.assertEqual({'message': 'Alignments are available for V, D and J genes only'}, response.get_json())

    def test_unknown_asc_returns_404_not_an_empty_alignment(self):
        self.short_name_ighv_dataset()  # Human IGH on the AIRR-seq side only, nothing under this ASC

        response = self.client.get('/api/refbook/asc_alignment/Human/IGH/IGHV9-9')

        # collect_asc_sequences comes back empty here, which is what turns into a 404 rather than an empty string; /asc_seqs
        # reports the same gap as an empty list instead.
        self.assertEqual(404, response.status_code)
        self.assertEqual({'message': 'No sequences for IGHV9-9'}, response.get_json())

    def test_allele_filter_keeps_the_reference_when_fewer_than_two_wanted(self):
        self.short_name_ighv_dataset()  # Human IGH on the AIRR-seq side only, three short-named alleles

        base_url = '/api/refbook/asc_alignment/Human/IGH/IGHV3-20'
        one_requested = self.client.get(f'{base_url}?alleles=IGHV3-20*03').get_json()['alignment']
        two_requested = self.client.get(f'{base_url}?alleles=IGHV3-20*02,IGHV3-20*03').get_json()['alignment']

        # One requested allele has nothing to be read against, so the gene's alphabetically first one is added back; two
        # requested alleles need no reference and stay as they were. 'IGHV3-20*01' sorts before every other name here, which
        # is what min(recs) picks when all three are collected.
        self.assertEqual({'IGHV3-20*01', 'IGHV3-20*03'}, self.rendered_rows(one_requested))
        self.assertEqual({'IGHV3-20*02', 'IGHV3-20*03'}, self.rendered_rows(two_requested))

    def test_long_allele_names_are_labelled_in_the_legend(self):
        database = self.add_repertoire_dataset()  # Human IGH on the AIRR-seq side only
        study_row = database.study('PRJ-A')
        sample_row = database.sample(study_row, 'samples_a')

        v_gene = database.gene('IGHV3-20', 'IGHV')
        shared_sequence = 'ACGTAGCATGCCGTTAGCATGCCGTAGCTAA'

        # Every allele gets the same sequence, so a label can only differ from its name: one truncated pair shares 25
        # characters and then diverges, and one long stem gets an abbreviated stem plus a suffix token.
        for allele_name in ('IGHV3-20*99', LONG_STEM_ALLELE, TRUNCATED_ALLELE_A, TRUNCATED_ALLELE_B):
            database.link(database.allele(v_gene, allele_name, seq=shared_sequence), sample_row)

        legend = self.client.get('/api/refbook/asc_alignment/Human/IGH/IGHV3-20').get_json()['legend']

        # The truncated pair shares its first NAME_LIMIT - 1 (25) characters and differ only after that, so both labels come
        # out identical and the later one takes '#2'; sorted order puts TRUNCATED_ALLELE_A ahead of B. 'IGHV3-20*99' is the
        # only name never abbreviated — it is 12 characters long, under NAME_LIMIT — so nothing maps back to it either.
        truncated_prefix = TRUNCATED_ALLELE_A[:25] + '~'

        # The stem branch keeps everything up to the first '_' after the star, then states how many fields follow it and a
        # three-character base36 token from FNV-1a of the remainder. That token is mirrored byte-for-byte in gene-naming.ts
        # and cannot be recomputed by hand, so its shape is pinned rather than its value.
        stem_label_pattern = re.compile(rf'\A{re.escape(LONG_STEM_ALLELE[:12])}\+3~[0-9a-z]{{3}}\Z')
        stem_labels = [label for label in legend if stem_label_pattern.match(label)]

        # One stem entry, one truncated entry and its '#2' twin: three distinct labels back to four distinct names.
        self.assertEqual(len(legend), 3)
        self.assertEqual(len(stem_labels), 1)
        self.assertNotIn('IGHV3-20*99', legend.values())
        self.assertEqual(TRUNCATED_ALLELE_A, legend[truncated_prefix])
        self.assertEqual(TRUNCATED_ALLELE_B, legend[truncated_prefix + '#2'])
        self.assertEqual(LONG_STEM_ALLELE, legend[stem_labels[0]])

    def test_rendered_alignment_is_reused_until_the_dataset_changes(self):
        database = self.short_name_ighv_dataset()  # Human IGH on the AIRR-seq side only, three short-named alleles
        first = self.client.get('/api/refbook/asc_alignment/Human/IGH/IGHV3-20').get_json()['alignment']

        v_gene = database.gene('IGHV3-20', 'IGHV')  # a fourth allele under the same ASC, and a new build date on top
        database.created = datetime(2025, 1, 1)
        samples_d = database.sample(database.study('PRJ-B'), 'samples_d')
        database.link(database.allele(v_gene, 'IGHV3-20*77', seq='ACGTAGCATGCCGTTAGCATGCCGTAGCTAA'), samples_d)

        second = self.client.get('/api/refbook/asc_alignment/Human/IGH/IGHV3-20').get_json()['alignment']

        # dataset_stamp(species, locus) hashes each provider's created value into the cache key, so a new build invalidates
        # what was rendered before. Without it the cached render would come back and 'IGHV3-20*77' would be missing from the
        # rows this route serves; the alignment text itself is deterministic, so the difference is the one added allele.
        self.assertEqual({'IGHV3-20*01', 'IGHV3-20*02', 'IGHV3-20*03'}, self.rendered_rows(first))
        self.assertEqual({'IGHV3-20*01', 'IGHV3-20*02', 'IGHV3-20*03', 'IGHV3-20*77'}, self.rendered_rows(second))


class SummaryTests(RefbookFixture):
    """/summary: headline counts merged per species/locus rather than read off one database."""

    def ordinary_summary(self):
        """Three loci and four study names, one of which is held by a dataset with no rows.

            Human IGH   repertoire PRJ-ALPHA {samples_a1, samples_b1} + genomic PRJ-BETA {samples_c2}
            Human IGK   repertoire PRJ-GAMMA {samples_g1}             + an empty dataset on the other side
            Human IGLA  nothing registered anywhere in either map for it

        The two sides of one locus are two rows of the same Species/locus pair, so a case seeds each provider under its own
        (side, locus) key rather than reusing a locus: registering twice would replace the first provider.
        """

        repertoire_igh = self.add_repertoire_dataset(REPERTOIRE_LOCUS)  # Human IGH on the AIRR-seq side only
        study_alpha = repertoire_igh.study('PRJ-ALPHA')
        repertoire_igh.sample(study_alpha, 'samples_a1')
        repertoire_igh.sample(study_alpha, 'samples_b1')

        genomic_igh = self.add_genomic_dataset(REPERTOIRE_LOCUS)  # the same locus on the genomic side
        study_beta = genomic_igh.study('PRJ-BETA')
        genomic_igh.sample(study_beta, 'samples_c2')

        repertoire_igk = self.add_repertoire_dataset(GENOMIC_ONLY_LOCUS)  # Human IGK, held on one side only
        repertoire_igk.sample(repertoire_igk.study('PRJ-GAMMA'), 'samples_g1')

        self.add_genomic_dataset('IGLA')  # Human IGLA: registered but empty, so it adds neither a sample nor a dataset

    def test_ordinary_summary_counts_every_locus(self):
        self.ordinary_summary()

        response = self.client.get('/api/refbook/summary')
        expected = {'samples': 4, 'projects': 3, 'datasets': 2, 'species': 1}

        # Sample names are unioned per locus rather than globally, so the empty dataset neither adds a sample nor counts as
        # a dataset — `names` has to be non-empty for that flag to move.
        self.assertEqual(200, response.status_code)
        self.assertEqual(expected, response.get_json())

    def test_shared_study_name_on_both_sides_counts_once(self):
        repertoire = self.add_repertoire_dataset(REPERTOIRE_LOCUS)
        study_shared = repertoire.study('PRJ-SHARED')  # the same name is also held genomically below
        repertoire.sample(study_shared, 'samples_s1')

        genomic = self.add_genomic_dataset(REPERTOIRE_LOCUS)
        genomic_study = genomic.study('PRJ-SHARED')
        genomic.sample(genomic_study, 'samples_s1')  # same study name and same sample name on both sides

        response = self.client.get('/api/refbook/summary')

        # Sample names are unioned per (species, locus) pair across both sides, so one sample name gives samples = 1 and the
        # shared study name gives projects = 1. datasets counts that union rather than the providers behind it: both sides of
        # this one locus contribute in a single pass, so one entry with rows is reported as one dataset even though two
        # providers hold data under it.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'samples': 1, 'projects': 1, 'datasets': 1, 'species': 1}, response.get_json())

    def test_empty_catalogue_reports_zeroes(self):
        response = self.client.get('/api/refbook/summary')

        # Nothing is registered anywhere, so every loop body never runs: zeroes rather than a failure.
        self.assertEqual(200, response.status_code)
        self.assertEqual({'samples': 0, 'projects': 0, 'datasets': 0, 'species': 0}, response.get_json())


if __name__ == '__main__':
    unittest.main()
