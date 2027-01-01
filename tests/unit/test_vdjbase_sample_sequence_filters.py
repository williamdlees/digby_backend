"""Sample and sequence filtering contracts for /api/repseq/samples and /api/repseq/sequences.

Issue #30 (python-314-regression-buildout): prove that sample and sequence requests return the
intended membership for individual and combined selectors, using real schemas and queries — no
mocked filtering or query execution. Expected membership is derived by hand from each synthetic
dataset rather than blessed from whatever a run happens to return; where current behaviour looks
like an existing quirk, the test pins it at reference behaviour and says so (the treatment
tests/unit/test_system_auth.py uses for unfixed baseline quirks).

Fixtures: two in-memory databases — one provider per dataset ('IGH' and 'IGK') — built from the
real model metadata. Every case gets its own providers, sessions and engines, which are disposed
on teardown, so no database, session or cache state can leak between cases (neither endpoint uses
the file caches only AllSamplesInfoApi reads, so no output state exists to leak either).

Join rows: join_ids() caches the processing rows shared by the default sample fixtures.

Hand-derived expectations used throughout:

  dataset 'IGH': studies IGH_A/IGH_B; patients P_S1 (synthetic=True) and P_S2 (False); samples
    S001 -> study IGH_A, patient P_S1, group 'PB',   reads=10
    S002 -> study IGH_B, patient P_S2, group '',     reads=None
    S003 -> study IGH_A, patient P_S1, group None,   reads=None
  dataset 'IGK': study IGK_A, patient P_K1 (synthetic=True), sample samples_K001.

  IGH only                   -> {samples_S001, samples_S002, samples_S003}
  IGH + IGK                  -> those plus samples_K001
  study_name == 'IGH_A'      -> {samples_S001, samples_S003}
  synthetic == 'Synthetic'   -> {samples_S001, samples_S003}    (only P_S1 is synthetic in IGH)
  allele == ['IGHV3-20*01']  -> {samples_S001}                  (the one allele-linked sample)
  sample_group '(blank)'     -> {samples_S002, samples_S003}    ('' and None; records rewrite None to '')

Sequence fixtures: dataset 'IGH' holds genes IGHV3-20 and IGKV3-20 with alleles IGHV3-20*01
(max_kdiff 0.5), IGHV3-20*02 and IGKV3-20*01 (novel); dataset 'IGK' holds gene IGHV7-4-1 with
allele IGHV7-4-1*02 and one AlleleAliasSets entry, so dataset 'IGK' exercises the alias extra
columns. Dataset 'IGH' also holds samples_SEQ_X carrying only IGHV3-20*01 through a hap='geno'
allele/sample link; a sample_id selector on that sample returns exactly that allele with
appears == 1.

Default sorting is by name ascending (the default sort spec names column 'name'), which for
dataset 'IGH' coincidentally matches gene alpha_order. The gene-order sort path only runs when
sort_by is explicitly an empty list; there, dataset 'IGK''s IGHV7-4-1*02 sorts last because its
gene has no entry in datasets[0]'s gene order (key 999).

Issue #74 fixed one defect found while pinning this behaviour: the sequences endpoint returned (not
raised) a werkzeug BadRequest object when page_size arrived without page_number, which flask-restx
tried to JSON-serialise and turned into an unserializable 500 that never reached the client. The
path now raises, so the request is answered as a proper 4xx carrying its message
(test_page_size_without_page_number_is_rejected_with_its_message). The samples endpoint answers the
same combination with (404, None), pinned as reference behaviour in
test_page_size_without_page_number_returns_404_body; that asymmetry stays unchanged.

The boolean-label filter crash originally reported for issue #73 was fixed by binding label-derived
Python booleans through 'in' membership (see the rep_*_bool_values handling in api/vdjbase/vdjbase.py);
positive membership assertions for both endpoints now cover that path, and the label mapping itself is
still exercised through uniques labels on the default request.

Issue #75 closed the `(blank)` semantics gap left by that fix: `GenoDetection.single_assignment` (the
'Single Assignment' samples selector) is nullable, but SQL membership never matches NULL rows, so
'(blank)' silently dropped undetermined samples while every non-boolean field expands '(blank)' to
null-or-empty. apply_boolean_label_filter now rebuilds blank specs as or(IN(booleans), IS NULL) for
all boolean-label filters; on the non-nullable sequence/patient-synthetic columns this is a no-op,
pinned as unchanged by test_synthetic_multi_label_filter_covers_all_samples and the two
novel blank-label tests in SequenceFilterTests.
"""

import json
import unittest
from decimal import Decimal
from unittest.mock import patch

from sqlalchemy import create_engine
from sqlalchemy.orm import sessionmaker

from tests.support import load_app

backend = load_app()

from api.vdjbase import vdjbase  # noqa: E402
from db.vdjbase_airr_model import DataPro, GenoDetection, Patient, Sample, SeqProtocol, Study, TissuePro  # noqa: E402
from db.vdjbase_model import Allele, AlleleAliasSets, AlleleConfidenceReport, AllelesSample, Base, Gene  # noqa: E402


class FilterDatabase:
    """Real-model stand-in for the deployed content provider.

    One engine per instance owns a private in-memory SQLite database created from the shared model
    metadata; get_session() hands out sessions bound to it, matching the ContentProvider contract
    the endpoints consume. Rows are seeded through one long-lived session so committed objects stay
    readable afterwards.
    """

    def __init__(self):
        self.engine = create_engine('sqlite://')
        Base.metadata.create_all(self.engine)
        self._session_factory = sessionmaker(bind=self.engine)
        # One long-lived seeding session keeps committed objects readable afterwards.
        self._seed_session = self._session_factory()
        self._join_ids = None

    def get_session(self):
        return self._session_factory()

    def seed(self, obj):
        self._seed_session.add(obj)
        self._seed_session.commit()
        return obj

    def join_ids(self):
        """The one-off join rows every sample needs; cached so each database holds exactly one."""

        if self._join_ids is None:
            self._join_ids = {model.__tablename__: self.seed(model()).id
                              for model in (GenoDetection, SeqProtocol, TissuePro, DataPro)}
        return self._join_ids


def make_gene(db, name, gene_type, family, alpha_order=None):
    """A real-schema gene row: type/family/species are non-nullable in the model."""

    return db.seed(Gene(name=name, type=gene_type, family=family, species='Homo sapiens',
                        alpha_order=alpha_order))


def make_allele(db, gene_id, name, is_single=False, low_confidence=False, novel=False,
                max_kdiff=Decimal('0')):
    """A real-schema allele row; every non-nullable model field gets a plausible value."""

    return db.seed(Allele(name=name, pipeline_name='', seq_len='150', similar='', appears=1,
                          gene_id=gene_id, is_single_allele=is_single,
                          low_confidence=low_confidence, novel=novel, max_kdiff=max_kdiff))


def make_sample(db, join_ids, study_id, patient_id, sample_name, group=None, reads=None):
    """A sample row wired to the cached join rows a single sample requires."""

    return db.seed(Sample(id=None, sample_name=sample_name, study_id=study_id,
                          patient_id=patient_id, geno_detection_id=join_ids['geno_detection'],
                          seq_protocol_id=join_ids['seq_protocol'], tissue_pro_id=join_ids['tissue_pro'],
                          data_pro_id=join_ids['data_pro'], sample_group=group, reads=reads))


class RepertoireProviderFixture(unittest.TestCase):
    """Shared case fixture: isolated provider databases, config patches and test client.

    Each case gets a fresh pair of providers; subclasses override _seed_providers() with their
    own dataset contents before any request is made.
    """

    def setUp(self):
        self.providers = {'IGH': FilterDatabase(), 'IGK': FilterDatabase()}
        self._seed_providers()
        config_patch = patch.dict(backend.app.config, JWT_USER='', JWT_PASSWORD='')
        config_patch.start()
        self.addCleanup(config_patch.stop)
        dbs_patch = patch.object(vdjbase, 'vdjbase_dbs', {'Human': self.providers})
        dbs_patch.start()
        self.addCleanup(dbs_patch.stop)
        self.client = backend.app.test_client()

    def tearDown(self):
        for provider in self.providers.values():
            provider.engine.dispose()

    def _seed_providers(self):
        """Seed the 'IGH' and 'IGK' providers; subclasses define their dataset contents."""
        raise NotImplementedError


class RepertoireFilterTests(RepertoireProviderFixture):
    """SamplesApi GET /api/repseq/samples/<species>/<datasets> contracts."""

    def _seed_providers(self):
        igh = self.providers['IGH']
        igh_ids = igh.join_ids()
        studies = {name: igh.seed(Study(study_name=name)).id for name in ('IGH_A', 'IGH_B')}
        p_s1 = igh.seed(Patient(synthetic=True, study_id=studies['IGH_A']))
        p_s2 = igh.seed(Patient(synthetic=False, study_id=studies['IGH_B']))

        self.s_igh_1 = make_sample(igh, igh_ids, studies['IGH_A'], p_s1.id,
                                   'samples_S001', group='PB', reads=10)
        make_sample(igh, igh_ids, studies['IGH_B'], p_s2.id, 'samples_S002', group='')
        # reads drives the numeric-sort ordering check; S003 stays NULL.
        make_sample(igh, igh_ids, studies['IGH_A'], p_s1.id, 'samples_S003', group=None)

        igk = self.providers['IGK']
        igk_study = igk.seed(Study(study_name='IGK_A')).id
        p_k1 = igk.seed(Patient(synthetic=True, study_id=igk_study))
        make_sample(igk, igk.join_ids(), igk_study, p_k1.id, 'samples_K001', group='TB')

        # The allele selector needs one allele linked to exactly one sample (dataset 'IGH').
        gene = make_gene(igh, 'IGHV3-20', 'IGHV', 'IGHV3')
        self.allele_ighv3 = make_allele(igh, gene.id, 'IGHV3-20*01', is_single=True)
        igh.seed(AllelesSample(allele_id=self.allele_ighv3.id, sample_id=self.s_igh_1.id,
                               hap='geno', kdiff=Decimal('0'), patient_id=p_s1.id))

    def get_samples(self, dataset, **query):
        return self.client.get(f'/api/repseq/samples/Human/{dataset}', query_string=query)

    @staticmethod
    def names(body):
        return sorted(record['sample_name'] for record in body['samples'])

    def test_default_request_returns_exact_membership_and_contract(self):
        response = self.get_samples('IGH')
        self.assertEqual(response.status_code, 200)
        body = response.get_json()
        # Membership derived by hand: dataset 'IGH' holds exactly these three samples.
        self.assertEqual(self.names(body), ['samples_S001', 'samples_S002', 'samples_S003'])
        self.assertEqual(sorted(body.keys()), ['page_size', 'pages', 'samples', 'total_items', 'uniques'])
        self.assertEqual(body['total_items'], 3)
        # No page_size given: the whole result set is returned and pages collapses to one.
        self.assertIsNone(body['page_size'])
        self.assertEqual(body['pages'], 1)
        for record in body['samples']:
            self.assertEqual(record['dataset'], 'IGH')

    def test_multiple_datasets_returns_union_membership(self):
        response = self.get_samples('IGH,IGK', cols=json.dumps(['sample_name']))
        self.assertEqual(response.status_code, 200)
        # Combined selector: three samples from 'IGH' plus the single one in 'IGK'.
        self.assertEqual(self.names(response.get_json()),
                         ['samples_K001', 'samples_S001', 'samples_S002', 'samples_S003'])

    def test_cols_subset_returns_only_requested_plus_auto_columns(self):
        response = self.get_samples('IGH', cols=json.dumps(['sample_name']))
        self.assertEqual(response.status_code, 200)
        body = response.get_json()
        # Pinned reference behaviour: sample_id is always selected by the endpoint and never
        # requested; beyond that only dataset/repertoire_id/species_id and the row id are added.
        expected_keys = {'sample_name', 'dataset', 'repertoire_id', 'species_id', 'id', 'sample_id'}
        for record in body['samples']:
            self.assertEqual(set(record), expected_keys)
        self.assertEqual(self.names(body), ['samples_S001', 'samples_S002', 'samples_S003'])

    def test_unknown_column_is_rejected_with_bad_request(self):
        response = self.get_samples('IGH', cols=json.dumps(['no_such_column']))
        # Pinned reference behaviour: a column outside the filter registry fails the request.
        self.assertEqual(response.status_code, 400)

    def test_invalid_page_size_value_is_rejected_with_bad_request(self):
        response = self.get_samples('IGH', page_size='not-an-integer')
        # reqparse validation runs before the endpoint body; type errors are a public contract.
        self.assertEqual(response.status_code, 400)

    def test_study_filter_returns_exact_membership_and_uniques(self):
        # Pinned reference behaviour: the study_name filter accepts a scalar value (a list here
        # would bind unequally against the string column). Membership derived by hand: only the
        # two samples collected under study IGH_A.
        query = {'filter': json.dumps([{'field': 'study_name', 'op': '==', 'value': 'IGH_A'}])}
        response = self.get_samples('IGH', **query)
        self.assertEqual(self.names(response.get_json()), ['samples_S001', 'samples_S003'])
        body = response.get_json()
        self.assertEqual(body['uniques']['study_name'], ['IGH_A'])
        self.assertEqual(body['total_items'], 2)

    def test_blank_filter_covers_empty_and_null_columns(self):
        query = {'filter': json.dumps([{'field': 'sample_group', 'op': '==', 'value': ['(blank)']}])}
        body = self.get_samples('IGH', **query).get_json()
        # S002 stores '' and S003 stores NULL; both satisfy the '(blank)' spec.
        self.assertEqual(self.names(body), ['samples_S002', 'samples_S003'])
        query['filter'] = json.dumps([{'field': 'sample_group', 'op': '==', 'value': '(blank)'}])
        self.assertEqual(self.names(self.get_samples('IGH', **query).get_json()), ['samples_S002', 'samples_S003'])

    def test_synthetic_boolean_filter_returns_exact_membership(self):
        query = {'filter': json.dumps([{'field': 'synthetic', 'op': '==', 'value': ['Synthetic']}])}
        body = self.get_samples('IGH', **query).get_json()
        # Derived by hand: only samples S001 and S003 belong to the synthetic patient P_S1;
        # S002 belongs to non-synthetic patient P_S2.
        self.assertEqual(self.names(body), ['samples_S001', 'samples_S003'])
        self.assertEqual(body['total_items'], 2)

    def test_synthetic_multi_label_filter_covers_all_samples(self):
        query = {'filter': json.dumps([{'field': 'synthetic', 'op': '==', 'value': ['Synthetic', '(blank)']}])}
        body = self.get_samples('IGH', **query).get_json()
        # Derived by hand: the second label maps to False, matching explicitly non-synthetic
        # patient P_S2's sample, so all three IGH samples satisfy the filter.
        self.assertEqual(self.names(body), ['samples_S001', 'samples_S002', 'samples_S003'])

    def test_allele_selector_returns_only_linked_samples(self):
        query = {'filter': json.dumps([{'field': 'allele', 'op': 'in', 'value': ['IGHV3-20*01']}])}
        # Derived by hand: only samples_S001 is linked to that allele name.
        self.assertEqual(self.names(self.get_samples('IGH', **query).get_json()), ['samples_S001'])

    def test_dataset_selector_filter_narrows_datasets(self):
        query = {'filter': json.dumps([{'field': 'dataset', 'op': '==', 'value': 'IGH'}])}
        body = self.get_samples('IGH,IGK', **query).get_json()
        # Pinned reference behaviour: the dataset entry filter compares against scalar dataset
        # names, so the value must be a plain string; combined selectors keep both requested
        # datasets listed while narrowing membership to 'IGH' rows.
        self.assertEqual(self.names(body), ['samples_S001', 'samples_S002', 'samples_S003'])
        self.assertEqual(sorted(body['uniques']['names_by_dataset']), ['IGH', 'IGK'])
        self.assertEqual(sorted(body['uniques']['names_by_dataset']['IGH']),
                         ['samples_S001', 'samples_S002', 'samples_S003'])
        self.assertEqual(body['uniques']['names_by_dataset']['IGK'], [])

    def test_dataset_selector_with_list_value_matches_nothing(self):
        query = {'filter': json.dumps([{'field': 'dataset', 'op': '==', 'value': ['IGH']}])}
        body = self.get_samples('IGH,IGK', **query).get_json()
        # Pinned reference behaviour: a list value is compared element-wise against scalar
        # dataset names and never matches, so every dataset entry is filtered out.
        self.assertEqual(body['samples'], [])
        self.assertEqual(body['total_items'], 0)

    def test_numeric_sort_puts_missing_values_last_on_descending(self):
        query = {'cols': json.dumps(['sample_name', 'reads']),
                 'sort_by': json.dumps([{'field': 'reads', 'order': 'desc'}])}
        names = [record['sample_name'] for record in self.get_samples('IGH', **query).get_json()['samples']]
        # Derived by hand: reads are S001=10, S002/S003=NULL; the descending numeric sort puts 10
        # first and the missing-value key (-1) last.
        self.assertEqual(names, ['samples_S001', 'samples_S002', 'samples_S003'])

    def test_sort_by_unselected_field_does_not_add_it_to_response(self):
        response = self.get_samples('IGH', cols=json.dumps(['sample_name']),
                                    sort_by=json.dumps([{'field': 'reads', 'order': 'desc'}]))
        self.assertEqual(response.status_code, 200)
        body = response.get_json()
        self.assertEqual([row['sample_name'] for row in body['samples']],
                         ['samples_S001', 'samples_S002', 'samples_S003'])
        self.assertNotIn('reads', body['uniques'])
        self.assertTrue(all('reads' not in row for row in body['samples']))

    def test_sort_and_filter_by_unselected_data_processing_field(self):
        igh = self.providers['IGH']
        igh._seed_session.query(DataPro).one().primary_annotation = 'alpha'
        other = igh.seed(DataPro(primary_annotation='zeta'))
        self.s_igh_1.data_pro_id = other.id
        igh._seed_session.commit()

        response = self.get_samples('IGH', cols=json.dumps(['sample_name']),
                                    sort_by=json.dumps([{'field': 'primary_annotation', 'order': 'desc'}]))
        self.assertEqual(response.status_code, 200)
        body = response.get_json()
        self.assertEqual(body['total_items'], 3)
        self.assertEqual([row['sample_name'] for row in body['samples']],
                         ['samples_S001', 'samples_S002', 'samples_S003'])
        self.assertTrue(all('primary_annotation' not in row for row in body['samples']))

        response = self.get_samples('IGH', cols=json.dumps(['sample_name']), filter=json.dumps([
            {'field': 'primary_annotation', 'op': '==', 'value': 'zeta'},
        ]))
        self.assertEqual(response.status_code, 200)
        self.assertEqual(self.names(response.get_json()), ['samples_S001'])

    def test_scalar_boolean_label_selects_matching_samples(self):
        query = {'filter': json.dumps([{'field': 'synthetic', 'op': '==', 'value': 'Synthetic'}])}
        self.assertEqual(self.names(self.get_samples('IGH', **query).get_json()), ['samples_S001', 'samples_S003'])

        for value in ('unknown', ['Synthetic', 'unknown']):
            query = {'filter': json.dumps([{'field': 'synthetic', 'op': '==', 'value': value}])}
            self.assertEqual(self.get_samples('IGH', **query).status_code, 400)

    def test_invalid_json_and_wrong_shapes_are_bad_requests(self):
        cases = {
            'cols': ['[', 'null', '"sample_name"', '[1]'],
            'filter': ['[', 'null', '{}', '[{"field": 1}]',
                       '[{"field":"dataset","op":"bad","value":"IGH"}]',
                       '[{"field":"dataset","op":">","value":null}]',
                       '[{"field":"allele","op":"is_null"}]',
                       '[{"field":"study_name","op":">","value":null}]',
                       '[{"field":"study_name","op":"in","value":"IGH_A"}]'],
            'sort_by': ['[', 'null', '["reads"]', '[{"field":"reads","order":"wrong"}]',
                        '[{"field":"missing","order":"asc"}]', '[{"field":"genotypes","order":"asc"}]'],
        }
        for field, values in cases.items():
            for value in values:
                with self.subTest(field=field, value=value):
                    response = self.get_samples('IGH', **{field: value})
                    self.assertEqual(response.status_code, 400)
                    self.assertIn(field, response.get_json()['message'])

    def test_default_sort_by_name_is_a_no_op(self):
        response = self.get_samples('IGH')
        body = response.get_json()
        # Pinned reference behaviour: the default sort spec names column 'name', which is not in
        # the sample filter registry, so no ordering is applied and records keep query order.
        self.assertEqual([record['sample_name'] for record in body['samples']],
                         ['samples_S001', 'samples_S002', 'samples_S003'])

    def test_pagination_slices_and_counts(self):
        first = self.get_samples('IGH', cols=json.dumps(['sample_name']), page_size=2, page_number=0).get_json()
        # 0-based pages: the first slice is insertion-order rows S001 and S002.
        self.assertEqual([record['sample_name'] for record in first['samples']],
                         ['samples_S001', 'samples_S002'])
        self.assertEqual((first['total_items'], first['pages']), (3, 2))
        last = self.get_samples('IGH', cols=json.dumps(['sample_name']), page_size=2, page_number=1).get_json()
        self.assertEqual([record['sample_name'] for record in last['samples']], ['samples_S003'])

    def test_page_size_without_page_number_returns_404_body(self):
        response = self.get_samples('IGH', page_size=2)
        # Pinned reference behaviour: paging without a page index answers HTTP 200 with a bare
        # JSON body of 404 (the endpoint returns (404, None), which Flask serialises as data).
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.get_json(), 404)

    def test_unknown_dataset_returns_empty_list_with_not_found(self):
        response = self.get_samples('NO_SUCH_DATASET')
        # Pinned reference behaviour: an unknown dataset is a 404 whose body is still an empty list.
        self.assertEqual(response.status_code, 404)
        self.assertEqual(response.get_json(), [])


class SingleAssignmentBlankFilterTests(RepertoireProviderFixture):
    """'(blank)' on the nullable 'Single Assignment' label must cover NULL rows (issue #75).

    GenoDetection.single_assignment is the only boolean-label column in the samples registry that
    can be NULL — a sample with no determination stored. On SQL membership semantics `IN (False)`
    silently excludes those rows, so '(blank)' there would mean only "explicitly False" while every
    non-boolean field expands '(blank)' to null-or-empty. Both fixtures below must satisfy the
    selector: one stores NULL (undetermined), one stores False.
    """

    def _seed_providers(self):
        igh = self.providers['IGH']
        join_ids = igh.join_ids()
        study_id = igh.seed(Study(study_name='IGH_A')).id
        patient_id = igh.seed(Patient(synthetic=True, study_id=study_id)).id

        # Undetermined sample: the shared cached geno_detection row stores single_assignment NULL.
        make_sample(igh, join_ids, study_id, patient_id, 'samples_S_UND')
        # Explicitly not single-assigned: a private geno_detection row with single_assignment False.
        false_row = igh.seed(GenoDetection(single_assignment=False))
        make_sample(igh, {**join_ids, 'geno_detection': false_row.id}, study_id, patient_id,
                    'samples_S_FALSE')

    def get_samples(self, **query):
        return self.client.get('/api/repseq/samples/Human/IGH', query_string=query)

    @staticmethod
    def names(body):
        return sorted(record['sample_name'] for record in body['samples'])

    def test_blank_filter_covers_null_and_false_rows(self):
        # Issue #75 reproduction: '(blank)' must return the NULL (undetermined) sample too.
        query = {'filter': json.dumps([{'field': 'Single Assignment', 'op': '==',
                                        'value': ['(blank)']}])}
        # Derived by hand: only samples_S_UND is undetermined and samples_S_FALSE explicitly False;
        # both are the whole dataset, so every row must satisfy the selector.
        self.assertEqual(self.names(self.get_samples(**query).get_json()),
                         ['samples_S_FALSE', 'samples_S_UND'])

    def test_blank_and_true_labels_cover_all_rows(self):
        query = {'filter': json.dumps([{'field': 'Single Assignment', 'op': '==',
                                        'value': ['Single', '(blank)']}])}
        self.assertEqual(self.names(self.get_samples(**query).get_json()),
                         ['samples_S_FALSE', 'samples_S_UND'])

    def test_true_label_alone_does_not_expand_to_null_rows(self):
        query = {'filter': json.dumps([{'field': 'Single Assignment', 'op': '==',
                                        'value': ['Single']}])}
        # Derived by hand: no sample is single-assigned; the non-null label must not pull NULL rows.
        self.assertEqual(self.names(self.get_samples(**query).get_json()), [])


class SequenceFilterTests(RepertoireProviderFixture):
    """SequencesApi GET /api/repseq/sequences/<species>/<datasets> contracts."""

    def _seed_providers(self):
        igh = self.providers['IGH']
        join_ids = igh.join_ids()
        genes = {'IGHV3-20': make_gene(igh, 'IGHV3-20', 'IGHV', 'IGHV3', alpha_order=5),
                 'IGKV3-20': make_gene(igh, 'IGKV3-20', 'IGKV', 'IGKV3', alpha_order=6)}
        # max_kdiff is non-nullable, so every allele carries a value; the contract still
        # formats it (Decimal -> two-decimal text).
        self.a_ighv3 = make_allele(igh, genes['IGHV3-20'].id, 'IGHV3-20*01',
                                   is_single=True, max_kdiff=Decimal('0.5'))
        make_allele(igh, genes['IGHV3-20'].id, 'IGHV3-20*02', is_single=False)
        make_allele(igh, genes['IGKV3-20'].id, 'IGKV3-20*01', novel=True)

        # The sample_id selector needs one sample carrying exactly one allele via hap='geno'.
        study_igh = igh.seed(Study(study_name='IGH_A')).id
        patient_seq = igh.seed(Patient(study_id=study_igh)).id
        seq_sample = make_sample(igh, join_ids, study_igh, patient_seq, 'samples_SEQ_X')
        igh.seed(AllelesSample(allele_id=self.a_ighv3.id, sample_id=seq_sample.id, hap='geno',
                               kdiff=Decimal('0'), patient_id=patient_seq))

        igk = self.providers['IGK']
        gene_ighv7 = make_gene(igk, 'IGHV7-4-1', 'IGHV', 'IGHV7', alpha_order=3)
        make_allele(igk, gene_ighv7.id, 'IGHV7-4-1*02', low_confidence=True)
        # One alias set in dataset 'IGK' only: exercise the extra_cols contract there.
        igk.seed(AlleleAliasSets(set_name='IGHV_ALIAS', alias_number=1))

    def get_sequences(self, dataset, **query):
        return self.client.get(f'/api/repseq/sequences/Human/{dataset}', query_string=query)

    @staticmethod
    def names(body):
        return sorted(record['name'] for record in body['samples'])

    def test_default_request_returns_exact_membership_and_contract(self):
        response = self.get_sequences('IGH')
        self.assertEqual(response.status_code, 200)
        body = response.get_json()
        # Pinned reference behaviour: the default sort is by name ascending; here that order
        # happens to match gene alpha_order (5 before 6).
        self.assertEqual([record['name'] for record in body['samples']],
                         ['IGHV3-20*01', 'IGHV3-20*02', 'IGKV3-20*01'])
        self.assertEqual(sorted(body.keys()),
                         ['extra_cols', 'page_size', 'pages', 'samples', 'total_items', 'uniques'])
        self.assertEqual((body['total_items'], body['page_size'], body['pages']), (3, None, 1))
        # Dataset 'IGH' has no alias set registered, so the extra columns stay empty.
        self.assertEqual(body['extra_cols'], [])
        for record in body['samples']:
            self.assertEqual(record['dataset'], 'IGH')

    def test_multiple_datasets_orders_by_name(self):
        body = self.get_sequences('IGH,IGK').get_json()
        # Pinned reference behaviour: gene ordering is only read from datasets[0] when sort_by is
        # explicitly empty; the default name sort orders every record's name alphabetically.
        self.assertEqual([record['name'] for record in body['samples']],
                         ['IGHV3-20*01', 'IGHV3-20*02', 'IGHV7-4-1*02', 'IGKV3-20*01'])

    def test_explicit_empty_sort_by_uses_gene_order(self):
        query = {'sort_by': json.dumps([])}
        body = self.get_sequences('IGH,IGK', **query).get_json()
        # Pinned reference behaviour: with no sort specs the gene-order path runs; genes missing
        # from datasets[0]'s order get key 999 and sort last regardless of their own alpha_order.
        self.assertEqual([record['name'] for record in body['samples']],
                         ['IGHV3-20*01', 'IGHV3-20*02', 'IGKV3-20*01', 'IGHV7-4-1*02'])

    def test_cols_subset_returns_exact_record_contract_and_decimal_formatting(self):
        query = {'cols': json.dumps(['name', 'max_kdiff'])}
        body = self.get_sequences('IGH', **query).get_json()
        # Pinned reference behaviour: igsnper_plot_path is always present in sequence records,
        # empty here because no allele carries a path.
        expected_keys = {'name', 'max_kdiff', 'dataset', 'igsnper_plot_path'}
        for record in body['samples']:
            self.assertEqual(set(record), expected_keys)
        records = {record['name']: record for record in body['samples']}
        # max_kdiff is non-nullable, so the model forces a value on every allele; the contract
        # publishes it as two-decimal text.
        self.assertEqual(records['IGHV3-20*01']['max_kdiff'], '0.50')
        self.assertEqual(records['IGKV3-20*01']['max_kdiff'], '0.00')

    def test_gene_name_ilike_filter_returns_exact_membership(self):
        query = {'filter': json.dumps([{'field': 'gene_name', 'op': 'ilike', 'value': 'IGHV%'}])}
        # Derived by hand: both IGHV3-20 alleles share the gene; IGKV3-20*01 does not.
        self.assertEqual(self.names(self.get_sequences('IGH', **query).get_json()),
                         ['IGHV3-20*01', 'IGHV3-20*02'])

    def test_novel_boolean_filter_returns_exact_membership(self):
        query = {'filter': json.dumps([{'field': 'novel', 'op': '==', 'value': ['Novel']}])}
        body = self.get_sequences('IGH', **query).get_json()
        # Derived by hand: IGKV3-20*01 is the only allele in dataset 'IGH' seeded as novel.
        self.assertEqual(self.names(body), ['IGKV3-20*01'])

    def test_is_single_allele_boolean_filter_returns_exact_membership(self):
        query = {'filter': json.dumps([{'field': 'is_single_allele', 'op': '==', 'value': ['Unambiguous']}])}
        body = self.get_sequences('IGH', **query).get_json()
        # Derived by hand: IGHV3-20*01 is the only unambiguous allele in dataset 'IGH';
        # IGHV3-20*02 and IGKV3-20*01 are ambiguous.
        self.assertEqual(self.names(body), ['IGHV3-20*01'])

    def test_low_confidence_boolean_filter_spans_datasets(self):
        query = {'filter': json.dumps([{'field': 'low_confidence', 'op': '==', 'value': ['Low Confidence']}])}
        body = self.get_sequences('IGH,IGK', **query).get_json()
        # Derived by hand: only IGHV7-4-1*02 in dataset 'IGK' is seeded as low-confidence.
        self.assertEqual(self.names(body), ['IGHV7-4-1*02'])

    def test_novel_blank_label_covers_non_true_rows_on_non_nullable_column(self):
        # Issue #75 extension pinned as reference behaviour: the sequence boolean columns never
        # store NULL, so selecting True + '(blank)' adds no membership there — every allele must
        # still satisfy the spec (the blank expands to IS NULL, which matches nothing here).
        query = {'filter': json.dumps([{'field': 'novel', 'op': '==',
                                        'value': ['Novel', '(blank)']}])}
        self.assertEqual(self.names(self.get_sequences('IGH', **query).get_json()),
                         ['IGHV3-20*01', 'IGHV3-20*02', 'IGKV3-20*01'])

    def test_novel_blank_only_keeps_explicitly_false_rows(self):
        # Derived by hand: with no NULL rows to cover, a '(blank)'-only spec matches just the
        # alleles explicitly stored as False (IGHV3-20*01 and *02); IGKV3-20*01 is True. The
        # IS NULL branch contributes nothing here.
        query = {'filter': json.dumps([{'field': 'novel', 'op': '==', 'value': ['(blank)']}])}
        self.assertEqual(self.names(self.get_sequences('IGH', **query).get_json()),
                         ['IGHV3-20*01', 'IGHV3-20*02'])

    def test_boolean_record_and_unique_labels_use_public_mapping(self):
        body = self.get_sequences('IGH').get_json()
        # Records keep the raw booleans; uniques carry the public labels derived by the same
        # label mapping the filter path converts values with: True->'Unambiguous', else '(blank)'.
        single_allele_flags = [record['is_single_allele'] for record in body['samples']]
        self.assertEqual(sorted([label for label in body['uniques']['is_single_allele']]),
                         ['(blank)', 'Unambiguous'])
        self.assertTrue(any(value is True for value in single_allele_flags))

    def test_sample_id_selector_returns_linked_allele_with_appears(self):
        query = {'filter': json.dumps([{'field': 'sample_id', 'value': {'IGH': ['samples_SEQ_X']}}])}
        records = self.get_sequences('IGH', **query).get_json()['samples']
        # Derived by hand: samples_SEQ_X carries only IGHV3-20*01 through its hap='geno' link,
        # found in one distinct patient.
        self.assertEqual([record['name'] for record in records], ['IGHV3-20*01'])
        self.assertEqual(records[0]['appears'], 1)

    def test_sample_id_selector_without_matching_alleles_returns_no_rows(self):
        for selection in ({}, {'IGH': ['missing']}, {'IGK': ['samples_SEQ_X']}):
            with self.subTest(selection=selection):
                query = {'filter': json.dumps([{'field': 'sample_id', 'value': selection}])}
                body = self.get_sequences('IGH', **query).get_json()
                self.assertEqual(body['samples'], [])
                self.assertEqual(body['total_items'], 0)

    def test_aggregate_filters_and_ordinary_filters_are_both_applied(self):
        igh = self.providers['IGH']
        igh.seed(AlleleConfidenceReport(allele_id=self.a_ighv3.id, category='test', notes='alpha note'))
        second = igh._seed_session.query(Allele).filter_by(name='IGHV3-20*02').one()
        igh.seed(AlleleConfidenceReport(allele_id=second.id, category='test', notes='beta note'))
        igh.seed(AlleleConfidenceReport(allele_id=second.id, category='test', notes='another note'))

        cases = [
            ([{'field': 'notes_count', 'op': 'in', 'value': [1]}], ['IGHV3-20*01']),
            ([{'field': 'notes_count', 'op': 'in', 'value': ['1']}], ['IGHV3-20*01']),
            ([{'field': 'notes_count', 'op': '>', 'value': 1}], ['IGHV3-20*02']),
            ([{'field': 'notes_count', 'op': '>', 'value': '1.5'}], ['IGHV3-20*02']),
            ([{'field': 'notes', 'op': 'ilike', 'value': '%alpha%'}], ['IGHV3-20*01']),
            ([{'field': 'notes', 'op': '==', 'value': ['(blank)']}], ['IGKV3-20*01']),
            ([{'field': 'gene_name', 'op': 'ilike', 'value': 'IGKV%'},
              {'field': 'notes_count', 'op': 'in', 'value': [1]}], []),
        ]
        for filters, expected in cases:
            with self.subTest(filters=filters):
                response = self.get_sequences('IGH', filter=json.dumps(filters))
                self.assertEqual(response.status_code, 200)
                self.assertEqual(self.names(response.get_json()), expected)

        response = self.get_sequences('IGH', cols=json.dumps(['name']), filter=json.dumps([
            {'field': 'notes_count', 'op': '>', 'value': 1},
        ]))
        self.assertEqual(response.status_code, 200)
        self.assertEqual([row['name'] for row in response.get_json()['samples']], ['IGHV3-20*02'])
        self.assertNotIn('notes_count', response.get_json()['samples'][0])

        response = self.get_sequences('IGH', cols=json.dumps(['name']),
                                     sort_by=json.dumps([{'field': 'notes_count', 'order': 'desc'}]))
        self.assertEqual(response.status_code, 200)
        self.assertEqual([row['name'] for row in response.get_json()['samples']],
                         ['IGHV3-20*02', 'IGHV3-20*01', 'IGKV3-20*01'])
        self.assertTrue(all('notes_count' not in row and 'notes' not in row
                            for row in response.get_json()['samples']))

    def test_empty_dataset_selection_returns_empty_response(self):
        query = {'filter': json.dumps([{'field': 'dataset', 'op': '==', 'value': 'MISSING'}])}
        response = self.get_sequences('IGH', **query)
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.get_json()['samples'], [])
        self.assertEqual(response.get_json()['total_items'], 0)

    def test_scalar_boolean_label_selects_matching_allele(self):
        query = {'filter': json.dumps([{'field': 'novel', 'op': '==', 'value': 'Novel'}])}
        self.assertEqual(self.names(self.get_sequences('IGH', **query).get_json()), ['IGKV3-20*01'])

    def test_gene_only_projection_and_unselected_sort_fields(self):
        response = self.get_sequences('IGH', cols=json.dumps(['gene_name']))
        self.assertEqual(response.status_code, 200)
        self.assertEqual([row['gene_name'] for row in response.get_json()['samples']],
                         ['IGHV3-20', 'IGHV3-20', 'IGKV3-20'])
        self.assertTrue(all('name' not in row for row in response.get_json()['samples']))

        response = self.get_sequences('IGH', cols=json.dumps(['name']),
                                     sort_by=json.dumps([{'field': 'novel', 'order': 'desc'}]))
        self.assertEqual(response.status_code, 200)
        body = response.get_json()
        self.assertEqual(body['samples'][0]['name'], 'IGKV3-20*01')
        self.assertNotIn('novel', body['uniques'])
        self.assertTrue(all('novel' not in row for row in body['samples']))

        response = self.get_sequences('IGH', cols=json.dumps(['gene_name']),
                                      filter=json.dumps([{'field': 'sample_id',
                                                          'value': {'IGH': ['samples_SEQ_X']}}]))
        self.assertEqual(response.status_code, 200)
        self.assertEqual([row['gene_name'] for row in response.get_json()['samples']], ['IGHV3-20'])
        self.assertNotIn('name', response.get_json()['samples'][0])

    def test_sort_by_alias_with_and_without_registered_alias_set(self):
        query = {'cols': json.dumps(['name']), 'sort_by': json.dumps([{'field': 'alias_1', 'order': 'asc'}])}
        response = self.get_sequences('IGH', **query)
        self.assertEqual(response.status_code, 200)
        self.assertEqual(len(response.get_json()['samples']), 3)
        self.assertTrue(all('alias_1' not in row for row in response.get_json()['samples']))

        response = self.get_sequences('IGK', **query)
        self.assertEqual(response.status_code, 200)
        self.assertIn('alias_1', response.get_json()['samples'][0])
        self.assertIn('alias_1', response.get_json()['uniques'])

    def test_invalid_json_and_wrong_shapes_are_bad_requests(self):
        cases = {
            'cols': ['[', 'null', '"name"', '[1]'],
            'filter': ['[', 'null', '{}', '[{"field": 1}]',
                       '[{"field":"dataset","op":"bad","value":"IGH"}]',
                       '[{"field":"dataset","op":">","value":null}]',
                       '[{"field":"name","op":">","value":null}]',
                       '[{"field":"notes_count","op":">","value":[1]}]',
                       '[{"field":"gene_name","op":"in","value":"IGHV3-20"}]',
                       '[{"field":"sample_id","op":"bad","value":{}}]',
                       '[{"field":"sample_id","value":{"IGH":"samples_SEQ_X"}}]'],
            'sort_by': ['[', 'null', '["name"]', '[{"field":"name","order":"wrong"}]',
                        '[{"field":"missing","order":"asc"}]', '[{"field":"sample_id","order":"asc"}]'],
        }
        for field, values in cases.items():
            for value in values:
                with self.subTest(field=field, value=value):
                    response = self.get_sequences('IGH', **{field: value})
                    self.assertEqual(response.status_code, 400)
                    self.assertIn(field, response.get_json()['message'])

    def test_dataset_selector_filter_narrows_datasets(self):
        query = {'filter': json.dumps([{'field': 'dataset', 'op': '==', 'value': 'IGH'}])}
        body = self.get_sequences('IGH,IGK', **query).get_json()
        # Combined selectors: the dataset entry (a scalar string) keeps only rows from dataset
        # 'IGH'. Pinned reference behaviour: uniques['dataset'] still lists both requested
        # datasets; the narrowing applies to membership only.
        self.assertEqual(self.names(body), ['IGHV3-20*01', 'IGHV3-20*02', 'IGKV3-20*01'])
        self.assertEqual(sorted(body['uniques']['dataset']), ['IGH', 'IGK'])

    def test_alias_set_produces_extra_columns(self):
        body = self.get_sequences('IGK').get_json()
        # Membership derived by hand: dataset 'IGK' holds only IGHV7-4-1*02.
        self.assertEqual([record['name'] for record in body['samples']], ['IGHV7-4-1*02'])
        expected = [{'id': 'alias_1', 'name': 'IGHV_ALIAS', 'hidden': False, 'type': 'string',
                     'size': 'small-col',
                     'description': 'name in IGHV_ALIAS set, if included in that set'}]
        self.assertEqual(body['extra_cols'], expected)

    def test_unknown_column_returns_empty_list_with_not_found(self):
        response = self.get_sequences('IGH', cols=json.dumps(['no_such_column']))
        # Pinned reference behaviour: unlike the samples endpoint (which raises BadRequest for
        # unknown columns), sequences answer an unknown column with a 404 and an empty list.
        self.assertEqual(response.status_code, 404)
        self.assertEqual(response.get_json(), [])

    def test_negative_page_parameters_return_empty_list(self):
        empty = self.get_sequences('IGH', page_size=-1).get_json()
        self.assertEqual(empty, [])
        empty_number = self.get_sequences('IGH', page_number=-1).get_json()
        # Pinned reference behaviour: these boundary parameters short-circuit to a bare empty
        # list instead of the normal contract object.
        self.assertEqual(empty_number, [])

    def test_page_size_without_page_number_is_rejected_with_its_message(self):
        response = self.get_sequences('IGH', page_size=2)
        # Derived from issue #74: paging requests must name a page index, so an unpaged request is
        # rejected as bad input. Asserting the whole body rules out the generic failure message that
        # this path used to fall through to; the validation message has to reach the client intact
        # instead of being dropped on serialisation.
        self.assertEqual(response.status_code, 400)
        body = response.get_json()
        self.assertEqual(body, {'message': 'page_number must be specified if page_size is specified'})

    def test_filter_matching_nothing_returns_empty_membership(self):
        query = {'filter': json.dumps([{'field': 'name', 'op': 'ilike', 'value': 'ZZZ%'}])}
        body = self.get_sequences('IGH', **query).get_json()
        self.assertEqual(body['samples'], [])
        self.assertEqual((body['total_items'], body['page_size'], body['pages']), (0, None, 1))

    def test_unknown_dataset_returns_empty_list(self):
        response = self.get_sequences('NO_SUCH_DATASET')
        # Pinned reference behaviour: unlike the samples endpoint, this answers 200 with [].
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.get_json(), [])


if __name__ == '__main__':
    unittest.main()
