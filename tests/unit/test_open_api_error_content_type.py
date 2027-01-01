"""API v1 declares its error envelopes as application/json (issue #114).

Every error body in ``api_v1/open_api.py`` used to be returned as the JSON *string* from
``ErrorResponse(...).model_dump_json()``. Flask gives a bare string the ``text/html``
content type, so one API answered the same kind of client-visible thing -- a JSON error
envelope -- with two different content types: ``text/html`` everywhere except
``handle_model_validation_errors``, which serializes through ``custom_jsonify`` and so
declared ``application/json``. Clients that honour ``Content-Type`` (strict JSON parsers,
some HTTP libraries, ``fetch`` wrappers that check the type before parsing) could not read
the first group at all.

Every error body is now built by ``error_jsonify``, so the whole namespace agrees on one
content type for the error envelope. That helper encodes the envelope itself rather than
calling ``custom_jsonify`` -- the failure it answers may be a serialization failure, and
issue #84 requires the stable body to survive the encoder failing -- but the content type
it declares is the same one. This module pins that:

* Every error route -- rejected client input (400) and unexpected failures (500) -- answers
  ``application/json`` with the same single-key ``{"message": ...}`` envelope.
* The validation handler keeps its content type, so the refactor that unified the two paths
  cannot silently regress the one that was already correct.
* Valid requests keep their existing bodies: only the failure paths changed.

Two boundaries are deliberately left unpinned here. The status code and wording of the
unsupported-dataset-type branches on the two sample-metadata routes belong to issue #116, so
those two cases assert the content type and envelope shape only. The content type of *success*
bodies is a separate question from this ticket and is likewise not asserted; see the follow-up
issue filed with #114.

Only external boundaries are mocked -- the species/dataset registry and the client API classes
-- so routing, model construction and serialization run for real, with no production data or
credentials. Expected values come from the rules in ``api_v1/open_api.py`` rather than from a
run of whatever it produced, and each test names the rule it pins.
"""

import contextlib
from datetime import datetime
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from tests.support import load_app

backend = load_app()

from api_v1 import open_api  # noqa: E402

SCIENTIFIC_NAME = 'Homo sapiens'
SCIENTIFIC_NAME_IN_URL = 'Homo%20sapiens'
INVALID_TYPE = 'metagenomics'

DATASET_TYPE_NOT_VALID = 'dataset type not valid'
SPECIES_NOT_FOUND = 'species not found'
UNABLE_TO_LIST_SPECIES = 'Unable to list species'
UNABLE_TO_LIST_DATASETS = 'Unable to list datasets'
UNABLE_TO_ASSEMBLE_SUBJECT_DATASETS = 'Unable to assemble subject datasets'

JSON = 'application/json'


class ErrorContentTypeTests(unittest.TestCase):

    def setUp(self):
        self.client = backend.app.test_client()
        # These routes are JWT protected and the unit configuration carries empty credentials,
        # which the guard accepts. Patched anyway so this suite never depends on a config file.
        config = patch.dict(backend.app.config, JWT_USER='', JWT_PASSWORD='', TESTING=True)
        config.start()
        self.addCleanup(config.stop)

    @staticmethod
    def registry():
        """One registered species/dataset pair, shaped like the real registries."""
        provider = SimpleNamespace(binomial=SCIENTIFIC_NAME, taxid='NCBITAXON:9606', created=datetime(2024, 1, 1))
        return {'Example': {'IGH': provider}}

    def assert_json_envelope(self, response, status_code, message=None):
        """Assert one failure answers a JSON error envelope, optionally with a given message.

        ``message`` is omitted where the ticket under work owns the wording, so this suite
        pins the content type and envelope shape without pre-empting that decision.
        """
        self.assertEqual(response.mimetype, JSON, f'{response.request.path} declared {response.mimetype}')
        self.assertEqual(response.status_code, status_code)
        # No force=True: a body Flask declared as something other than JSON must fail here.
        payload = response.get_json()
        self.assertEqual(list(payload), ['message'])
        if message is not None:
            self.assertEqual(payload['message'], message)

    def assert_json_envelope_any_error(self, response):
        """Assert a failure is a JSON error envelope whatever status or wording it carries."""
        self.assertGreaterEqual(response.status_code, 400)
        self.assert_json_envelope(response, response.status_code)

    def test_rejected_input_errors_declare_json(self):
        # Rejected client input is answered by validation alone, before any client work runs,
        # so these requests need no mocked boundary at all beyond a registry to resolve against.
        with contextlib.ExitStack() as stack:
            stack.enter_context(patch.object(open_api, 'genomic_dbs', self.registry()))
            responses = [
                (self.client.get(f'/api/v1/{INVALID_TYPE}/species'), 400, DATASET_TYPE_NOT_VALID),
                (self.client.get(f'/api/v1/{INVALID_TYPE}/datasets/{SCIENTIFIC_NAME_IN_URL}'), 400,
                 DATASET_TYPE_NOT_VALID),
                (self.client.get('/api/v1/genomic/subjects/Human/IGH'), 400, SPECIES_NOT_FOUND),
                (self.client.get('/api/v1/genomic/subject_genotype/Human/S1'), 400, SPECIES_NOT_FOUND),
                (self.client.get('/api/v1/airrseq/subject_genotype/Human/S1'), 400, SPECIES_NOT_FOUND),
                (self.client.get('/api/v1/genomic/all_subjects_genotype/Human'), 400, SPECIES_NOT_FOUND),
                (self.client.get('/api/v1/genomic/sample_metadata/Human/IGH/S1'), 400, SPECIES_NOT_FOUND),
            ]

        for response, status_code, message in responses:
            with self.subTest(url=response.request.path):
                self.assert_json_envelope(response, status_code, message)

    def test_unexpected_failure_envelopes_declare_json(self):
        # Each route group carries its own generic handler from #83, so every branch is reached
        # once: the two serialization handlers and both branches of the subject-datasets route.
        with contextlib.ExitStack() as stack:
            stack.enter_context(patch.object(open_api, 'genomic_dbs', self.registry()))
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            stack.enter_context(
                patch.object(open_api.SpeciesResponse, 'model_dump_json', side_effect=RuntimeError('boom')))
            stack.enter_context(
                patch.object(open_api.DatasetsResponse, 'model_dump_json', side_effect=RuntimeError('boom')))
            stack.enter_context(
                patch.object(open_api.genomic.SubjectsAPI, 'get', side_effect=RuntimeError('boom')))
            stack.enter_context(
                patch.object(open_api.vdjbase.SamplesApi, 'get', side_effect=RuntimeError('boom')))

            responses = [
                (self.client.get('/api/v1/genomic/species'), 500, UNABLE_TO_LIST_SPECIES),
                (self.client.get(f'/api/v1/genomic/datasets/{SCIENTIFIC_NAME_IN_URL}'), 500,
                 UNABLE_TO_LIST_DATASETS),
                (self.client.get('/api/v1/genomic/subjects/Example/IGH'), 500,
                 UNABLE_TO_ASSEMBLE_SUBJECT_DATASETS),
                (self.client.get('/api/v1/airrseq/subjects/Example/IGH'), 500,
                 UNABLE_TO_ASSEMBLE_SUBJECT_DATASETS),
            ]

        for response, status_code, message in responses:
            with self.subTest(url=response.request.path):
                self.assert_json_envelope(response, status_code, message)

    def test_validation_handler_keeps_declaring_json(self):
        # The one path that was already correct: unifying the construction must not move it.
        # Its message stays detailed rather than stable, which is what tells the two handlers
        # apart in the body.
        genomic_row = {'sample_id': 123, 'study_name': 'Study', 'sample_name': 'Subject_IGH_01', 'dataset': 'IGH'}
        airrseq_row = {'sample_id': 'S1', 'study_id': 'Study', 'sample_name': 'Subject_IGH_01',
                       'subject_id': 123, 'dataset': 'IGH'}

        with contextlib.ExitStack() as stack:
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            stack.enter_context(
                patch.object(open_api.genomic.SubjectsAPI, 'get',
                             return_value=({'samples': [genomic_row]}, 200)))
            stack.enter_context(
                patch.object(open_api.vdjbase.SamplesApi, 'get',
                             return_value=({'samples': [airrseq_row]}, 200)))

            responses = [self.client.get('/api/v1/genomic/subjects/Example/IGH'),
                         self.client.get('/api/v1/airrseq/subjects/Example/IGH')]

        for response in responses:
            with self.subTest(url=response.request.path):
                self.assert_json_envelope(response, 500)
                self.assertIn('Invalid response data', response.get_json()['message'])

    def test_metadata_type_rejections_declare_json_whatever_they_say(self):
        # Issue #116 owns the status code and wording of these two branches, so only the content
        # type and envelope shape are pinned here: whichever way that ticket lands, the body a
        # client reads must be declared JSON.
        with contextlib.ExitStack() as stack:
            stack.enter_context(patch.object(open_api, 'genomic_dbs', self.registry()))
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            responses = [self.client.get(f'/api/v1/{INVALID_TYPE}/sample_metadata/Example/IGH/S1'),
                         self.client.get(f'/api/v1/{INVALID_TYPE}/all_samples_metadata/Example/IGH')]

        for response in responses:
            with self.subTest(url=response.request.path):
                self.assert_json_envelope_any_error(response)

    def test_valid_requests_keep_their_bodies(self):
        # Only the failure paths changed, so a valid request answers the same document as before.
        # Success bodies are still returned as ``model_dump_json()`` strings and are parsed
        # leniently here: their content type is a separate question from this ticket.
        genomic_rows = {'samples': [{'sample_id': 'S1', 'study_name': 'Study', 'sample_name': 'Subject_IGH_01',
                                     'dataset': 'IGH'}]}
        airrseq_rows = {'samples': [{'sample_id': 'S1', 'study_id': 'Study', 'sample_name': 'Subject_IGH_01',
                                     'subject_id': 'SUBJ001', 'dataset': 'IGH'}]}

        with contextlib.ExitStack() as stack:
            stack.enter_context(patch.object(open_api, 'genomic_dbs', self.registry()))
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            stack.enter_context(
                patch.object(open_api.genomic.SubjectsAPI, 'get', return_value=(genomic_rows, 200)))
            stack.enter_context(
                patch.object(open_api.vdjbase.SamplesApi, 'get', return_value=(airrseq_rows, 200)))

            species = self.client.get('/api/v1/genomic/species')
            datasets = self.client.get(f'/api/v1/genomic/datasets/{SCIENTIFIC_NAME_IN_URL}')
            subjects = [(self.client.get(f'/api/v1/{dataset_type}/subjects/{SCIENTIFIC_NAME}/IGH'), dataset_type)
                        for dataset_type in ('genomic', 'airrseq')]

        self.assertEqual(species.status_code, 200)
        self.assertEqual(species.get_json(force=True),
                         {'species': [{'id': 'NCBITAXON:9606', 'label': SCIENTIFIC_NAME}]})

        self.assertEqual(datasets.status_code, 200)
        self.assertEqual(datasets.get_json(force=True)['datasets'][0]['locus'], 'IGH')

        for response, dataset_type in subjects:
            with self.subTest(dataset_type=dataset_type):
                self.assertEqual(response.status_code, 200)
                entry = response.get_json(force=True)['subject_datasets'][0]
                self.assertEqual(entry['study_name'], 'Study')
                self.assertEqual(entry['dataset'], 'IGH')


if __name__ == '__main__':
    unittest.main()
