"""API v1 answers invalid client input with 400, not 500 (issue #111).

Issue #47 approved HTTP 400 for rejected client input, but three route groups still answered
validation failures as server errors: the dataset-type checks in ``get_species`` and
``get_species_datasets``, and the species check in ``get_subject_datasets``. A caller that
sent an unsupported dataset type or a species token no registered database covered was told
the failure was on the server, so a client could not tell rejection from an outage.

Issue #117 extended the same contract to the dataset type on the subjects route: it dispatched
on ``type`` with no fallback branch, so an unsupported type fell through both branches, the view
returned None, and Flask answered a server error. The route now rejects an unsupported dataset
type with 400 and 'dataset type not valid', like the species and datasets routes.

This module covers that validation contract plus the parts of it that must not move with it:

* Rejected input is answered with 400 and the route's existing message -- 'dataset type not
  valid' for the dataset-type checks, 'species not found' on the subjects route.
* Rejection happens before any route work runs, so a request that would fail while assembling
  its response never reaches that work.
* Unexpected failures stay server errors: 500 with the stable message from #83, never the
  client-error status codes fixed here.
* Valid dataset types and scientific species names keep their existing behavior. API v1
  expects a scientific name such as 'Homo sapiens'; the registry key 'Human' is not an
  accepted substitute, so a request carrying it is invalid input like any other.

Only external boundaries are mocked -- the species/dataset registry dictionaries and the client
API classes -- so request routing, ``common_lookup`` and serialization all run for real, with no
production data or credentials required. Expected values come from the rules in
``api_v1/open_api.py`` rather than from a run of whatever it produced, and each test names the
rule it pins.
"""

import contextlib
from datetime import datetime
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from tests.support import load_app

backend = load_app()

from api_v1 import open_api  # noqa: E402

#: A dataset type these routes reject, and the scientific name they accept. Species tokens are
#: resolved through ``common_lookup``, so the registry key 'Human' is not an accepted substitute
#: for 'Homo sapiens': see test_unrecognized_species_token_is_a_client_error.
INVALID_TYPE = 'metagenomics'
SCIENTIFIC_NAME = 'Homo sapiens'
SCIENTIFIC_NAME_IN_URL = 'Homo%20sapiens'
DATASET_TYPE_NOT_VALID = 'dataset type not valid'
SPECIES_NOT_FOUND = 'species not found'
UNABLE_TO_LIST_SPECIES = 'Unable to list species'


class InvalidInputStatusTests(unittest.TestCase):

    def setUp(self):
        self.client = backend.app.test_client()
        # These routes are JWT protected and the unit configuration carries empty credentials, which
        # the guard accepts. Patched anyway so this suite never depends on a config file.
        config = patch.dict(backend.app.config, JWT_USER='', JWT_PASSWORD='', TESTING=True)
        config.start()
        self.addCleanup(config.stop)

    @staticmethod
    def registry():
        """One registered species/dataset pair, shaped like the real registries."""
        provider = SimpleNamespace(binomial=SCIENTIFIC_NAME, taxid='NCBITAXON:9606', created=datetime(2024, 1, 1))
        return {'Example': {'IGH': provider}}

    def assert_rejected(self, response, message):
        """Assert one rejected request is a client error carrying the existing message.

        Error bodies on these routes are JSON content returned as a string by ``model_dump_json()``,
        so Flask declares text/html rather than application/json; that pre-existing typing (#114) is
        out of scope here, so parse leniently and assert the body itself.
        """
        self.assertEqual(response.status_code, 400)
        payload = response.get_json(force=True)
        self.assertEqual(list(payload), ['message'])
        self.assertEqual(payload['message'], message)

    def test_unsupported_dataset_types_are_client_errors(self):
        # Both dataset-type checks reject before they touch the registry, so these requests are
        # answered by validation alone; the seeded registry is what a valid request answers from
        # (see test_valid_dataset_types_and_scientific_names_are_unchanged).
        with contextlib.ExitStack() as stack:
            log = stack.enter_context(patch.object(backend.app.logger, 'exception'))
            stack.enter_context(patch.object(open_api, 'genomic_dbs', self.registry()))
            responses = [(self.client.get(f'/api/v1/{INVALID_TYPE}/species'), f'/{INVALID_TYPE}/species'),
                         (self.client.get(f'/api/v1/{INVALID_TYPE}/datasets/{SCIENTIFIC_NAME_IN_URL}'),
                          f'/{INVALID_TYPE}/datasets/{SCIENTIFIC_NAME_IN_URL}')]

        for response, url in responses:
            with self.subTest(url=url):
                self.assert_rejected(response, DATASET_TYPE_NOT_VALID)

        # A rejected request is not a server error, so nothing is logged as one.
        self.assertEqual(log.call_count, 0)

    def test_unrecognized_species_token_is_a_client_error(self):
        # common_lookup resolves the scientific name against the registries, so 'Human' -- the
        # registry key -- does not resolve and the route rejects it. Both dataset types are pinned
        # because each carries its own branch after the check.
        with contextlib.ExitStack() as stack:
            log = stack.enter_context(patch.object(backend.app.logger, 'exception'))
            stack.enter_context(patch.object(open_api, 'genomic_dbs', self.registry()))

            # Reaching either client class would mean the token had been accepted, so each side's
            # client is mocked to fail loudly and then asserted never to have been called.
            rejected_call = AssertionError('unresolved species reached a client')
            genomic_client = stack.enter_context(
                patch.object(open_api.genomic.SubjectsAPI, 'get', side_effect=rejected_call))
            airrseq_client = stack.enter_context(
                patch.object(open_api.vdjbase.SamplesApi, 'get', side_effect=rejected_call))

            responses = [(self.client.get('/api/v1/genomic/subjects/Human/IGH'), '/genomic/subjects/Human/IGH'),
                         (self.client.get('/api/v1/airrseq/subjects/Human/IGH'), '/airrseq/subjects/Human/IGH')]

        for response, url in responses:
            with self.subTest(url=url):
                self.assert_rejected(response, SPECIES_NOT_FOUND)

        # The token never resolves, so neither dataset type attempted a client call.
        self.assertEqual(genomic_client.call_count, 0)
        self.assertEqual(airrseq_client.call_count, 0)
        self.assertEqual(log.call_count, 0)

    def test_unsupported_dataset_type_on_subjects_route_is_a_client_error(self):
        # Issue #117: the subjects route dispatches on dataset type with no fallback branch, so
        # an unsupported type used to fall through both branches, the view returned None, and
        # Flask answered a server error. The type is rejected like the dataset-type checks on
        # the species and datasets routes, before any client work runs.
        with contextlib.ExitStack() as stack:
            log = stack.enter_context(patch.object(backend.app.logger, 'exception'))
            stack.enter_context(patch.object(open_api, 'genomic_dbs', self.registry()))

            # Reaching either client class would mean the type had been accepted, so each side's
            # client is mocked to fail loudly and then asserted never to have been called.
            rejected_call = AssertionError('unsupported dataset type reached a client')
            genomic_client = stack.enter_context(
                patch.object(open_api.genomic.SubjectsAPI, 'get', side_effect=rejected_call))
            airrseq_client = stack.enter_context(
                patch.object(open_api.vdjbase.SamplesApi, 'get', side_effect=rejected_call))

            response = self.client.get(f'/api/v1/{INVALID_TYPE}/subjects/{SCIENTIFIC_NAME_IN_URL}/IGH')

        self.assert_rejected(response, DATASET_TYPE_NOT_VALID)

        # The type never selects a branch, so neither client was attempted and nothing was
        # logged as a server error.
        self.assertEqual(genomic_client.call_count, 0)
        self.assertEqual(airrseq_client.call_count, 0)
        self.assertEqual(log.call_count, 0)

    def test_valid_dataset_types_and_scientific_names_are_unchanged(self):
        genomic_rows = {'samples': [{'sample_id': 'S1', 'study_name': 'Study', 'sample_name': 'Subject_IGH_01',
                                     'dataset': 'IGH'}]}
        airrseq_rows = {'samples': [{'sample_id': 'S1', 'study_id': 'Study', 'sample_name': 'Subject_IGH_01',
                                     'subject_id': 'SUBJ001', 'dataset': 'IGH'}]}

        with contextlib.ExitStack() as stack:
            stack.enter_context(patch.object(open_api, 'genomic_dbs', self.registry()))
            stack.enter_context(
                patch.object(open_api.genomic.SubjectsAPI, 'get', return_value=(genomic_rows, 200)))
            stack.enter_context(
                patch.object(open_api.vdjbase.SamplesApi, 'get', return_value=(airrseq_rows, 200)))

            species = self.client.get('/api/v1/genomic/species')
            datasets = self.client.get(f'/api/v1/genomic/datasets/{SCIENTIFIC_NAME_IN_URL}')
            subjects = [(self.client.get(f'/api/v1/{dataset_type}/subjects/{SCIENTIFIC_NAME}/IGH'), dataset_type)
                        for dataset_type in ('genomic', 'airrseq')]

        self.assertEqual(species.status_code, 200)
        self.assertEqual(species.get_json(force=True), {'species': [{'id': 'NCBITAXON:9606',
                                                                    'label': SCIENTIFIC_NAME}]})

        self.assertEqual(datasets.status_code, 200)
        dataset = datasets.get_json(force=True)['datasets'][0]
        self.assertEqual(dataset['locus'], 'IGH')
        self.assertEqual(dataset['dataset'], 'IGH')

        # A scientific name resolves through common_lookup, so both branches assemble their rows.
        # Each branch keys the sample identifier off a different column: the genomic side off
        # sample_name, the airrseq side off sample_id.
        expected_identifiers = {'genomic': 'Subject_IGH_01', 'airrseq': 'S1'}

        for response, dataset_type in subjects:
            with self.subTest(dataset_type=dataset_type):
                self.assertEqual(response.status_code, 200)
                entry = response.get_json(force=True)['subject_datasets'][0]
                self.assertEqual(entry['sample_identifier'], expected_identifiers[dataset_type])
                self.assertEqual(entry['study_name'], 'Study')
                self.assertEqual(entry['dataset'], 'IGH')

    def test_invalid_input_is_rejected_before_the_route_works(self):
        # The validation branches run ahead of the guarded work, so a request that is invalid is
        # rejected even where assembling its response would fail. A valid dataset type under the same
        # failure stays a server error (#83 contract), which is what this pair pins: 400 belongs to
        # rejected input only, not to every failure on these routes.
        with contextlib.ExitStack() as stack:
            stack.enter_context(patch.object(open_api, 'genomic_dbs', self.registry()))
            stack.enter_context(
                patch.object(open_api.SpeciesResponse, 'model_dump_json', side_effect=RuntimeError('boom')))

            invalid_type = self.client.get(f'/api/v1/{INVALID_TYPE}/species')
            valid_type = self.client.get('/api/v1/genomic/species')

        with self.subTest(case='invalid dataset type'):
            self.assert_rejected(invalid_type, DATASET_TYPE_NOT_VALID)

        with self.subTest(case='valid dataset type'):
            self.assertEqual(valid_type.status_code, 500)
            payload = valid_type.get_json(force=True)
            self.assertEqual(list(payload), ['message'])
            self.assertEqual(payload['message'], UNABLE_TO_LIST_SPECIES)


if __name__ == '__main__':
    unittest.main()
