"""API v1 generic error handlers answer with stable messages, not exception text (issue #83).

Issue #79 gave the two sample-metadata routes a stable-error contract: an unexpected
failure is logged server-side and answered with a fixed message rather than ``str(e)``.
Three route groups still echoed exception text when that landed -- ``get_species``,
``get_species_datasets``, and both branches of ``get_subject_datasets`` -- so a failure
raised while serializing or assembling those routes could carry identifiers from source
payloads into a client-visible body.

This module covers that remaining disclosure surface plus the parts of the contract that
must not change with it:

* An unexpected failure inside a generic handler produces the route's stable message,
  carries no offending value into the response body, and logs once per failed request.
* Model validation failures keep reaching ``handle_model_validation_errors``, which
  answers with detailed field messages rather than the generic stable message.
* Valid requests are unchanged: the same mocked boundaries return their documents as
  before, since only the failure paths changed.

Only external boundaries are mocked -- the species/dataset registry dictionaries and the
client API classes -- so request routing, model construction and serialization all run for
real. Expected values come from the rules in ``api_v1/open_api.py`` rather than from a run
of whatever it produced, and each test names the rule it pins.
"""

import contextlib
from datetime import datetime
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from tests.support import load_app

backend = load_app()

from api_v1 import open_api  # noqa: E402

#: A value that only ever appears inside exception text, so a response body containing it
#: is proof the handler echoed ``str(e)`` rather than answering with the stable message.
SECRET = 'PATIENT-9999'
SECRET_ERROR = f"could not convert '{SECRET}' to str"

SPECIES_STABLE_MESSAGE = 'Unable to list species'
DATASETS_STABLE_MESSAGE = 'Unable to list datasets'
SUBJECT_DATASETS_STABLE_MESSAGE = 'Unable to assemble subject datasets'


class GenericHandlerDisclosureTests(unittest.TestCase):

    def setUp(self):
        self.client = backend.app.test_client()
        config = patch.dict(backend.app.config, JWT_USER='', JWT_PASSWORD='')
        config.start()
        self.addCleanup(config.stop)

    def assert_generic_failure(self, response, stable_message):
        """Assert one unexpected failure obeys the #79 contract."""
        self.assertEqual(response.status_code, 500)
        # Error bodies on these routes are JSON content returned as a string by
        # ``model_dump_json()``, so Flask declares text/html rather than application/json.
        # That pre-existing quirk is shared with the routes fixed in #79 and is out of
        # scope here; parse leniently and assert the body itself.
        payload = response.get_json(force=True)
        self.assertEqual(list(payload), ['message'])
        self.assertEqual(payload['message'], stable_message)
        self.assertNotIn(SECRET, response.get_data(as_text=True))

    def assert_logged(self, log, message, count):
        """Assert one server-side exception log per failed request, and nothing else."""
        self.assertEqual(log.call_count, count)
        for call in log.mock_calls:
            self.assertEqual(call[1][0], message)

    def test_species_serialization_failure_is_logged_without_disclosure(self):
        # get_species wraps the serialization of an already-built response object, so a
        # failure inside model_dump_json() is the only way to reach its generic handler.
        provider = SimpleNamespace(binomial='Example species', taxid='NCBITAXON:9606')

        with contextlib.ExitStack() as stack:
            log = stack.enter_context(patch.object(backend.app.logger, 'exception'))
            stack.enter_context(patch.object(open_api, 'genomic_dbs', {'Example': {'IGH': provider}}))
            stack.enter_context(patch.object(open_api.SpeciesResponse, 'model_dump_json', side_effect=RuntimeError(SECRET_ERROR)))
            response = self.client.get('/api/v1/genomic/species')

        self.assert_generic_failure(response, SPECIES_STABLE_MESSAGE)
        self.assert_logged(log, 'Error serializing the species response', 1)

    def test_datasets_serialization_failure_is_logged_without_disclosure(self):
        provider = SimpleNamespace(binomial='Example species', created=datetime(2024, 1, 1))

        with contextlib.ExitStack() as stack:
            log = stack.enter_context(patch.object(backend.app.logger, 'exception'))
            stack.enter_context(patch.object(open_api, 'genomic_dbs', {'Example': {'IGH': provider}}))
            stack.enter_context(patch.object(open_api.DatasetsResponse, 'model_dump_json', side_effect=RuntimeError(SECRET_ERROR)))
            response = self.client.get('/api/v1/genomic/datasets/Example%20species')

        self.assert_generic_failure(response, DATASETS_STABLE_MESSAGE)
        self.assert_logged(log, 'Error serializing the dataset response', 1)

    def test_subject_datasets_client_failure_is_logged_without_disclosure(self):
        # Both dataset types branch on the URL's dataset type and then share one handler
        # body per branch, so each must answer with the same stable message.
        with contextlib.ExitStack() as stack:
            log = stack.enter_context(patch.object(backend.app.logger, 'exception'))
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            stack.enter_context(
                patch.object(open_api.genomic.SubjectsAPI, 'get', side_effect=RuntimeError(SECRET_ERROR)))
            stack.enter_context(
                patch.object(open_api.vdjbase.SamplesApi, 'get', side_effect=RuntimeError(SECRET_ERROR)))

            responses = [self.client.get('/api/v1/genomic/subjects/Example/IGH'),
                         self.client.get('/api/v1/airrseq/subjects/Example/IGH')]

        for response in responses:
            self.assert_generic_failure(response, SUBJECT_DATASETS_STABLE_MESSAGE)
        self.assert_logged(log, 'Error assembling subject datasets', len(responses))

    def test_subject_datasets_assembly_failure_is_logged_without_disclosure(self):
        # The handlers also cover the rows a client returned: assembly happens inside the
        # guarded block, so a failure while building one row must not reach the body.
        rows = {'samples': [{'sample_id': 'S1', 'study_name': 'Study', 'sample_name': 'Subject_1',
                             'dataset': 'IGH'}]}

        with contextlib.ExitStack() as stack:
            log = stack.enter_context(patch.object(backend.app.logger, 'exception'))
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            stack.enter_context(patch.object(open_api.genomic.SubjectsAPI, 'get', return_value=(rows, 200)))
            stack.enter_context(patch.object(open_api.vdjbase.SamplesApi, 'get', return_value=(rows, 200)))
            stack.enter_context(patch.object(open_api, 'SubjectDataset', side_effect=RuntimeError(SECRET_ERROR)))

            responses = [self.client.get('/api/v1/genomic/subjects/Example/IGH'),
                         self.client.get('/api/v1/airrseq/subjects/Example/IGH')]

        for response in responses:
            self.assert_generic_failure(response, SUBJECT_DATASETS_STABLE_MESSAGE)
        self.assert_logged(log, 'Error assembling subject datasets', len(responses))

    def test_model_validation_failures_keep_their_detailed_message(self):
        # A validation failure is a documented client-data problem, not an unexpected one:
        # it must still reach handle_model_validation_errors rather than the generic
        # handler, so no server-side exception log is written for it.
        genomic_row = {'sample_id': 123, 'study_name': 'Study', 'sample_name': 'Subject_1', 'dataset': 'IGH'}
        airrseq_row = {'sample_id': 'S1', 'study_id': 'Study', 'sample_name': 'Subject_1',
                       'subject_id': 123, 'dataset': 'IGH'}

        with contextlib.ExitStack() as stack:
            log = stack.enter_context(patch.object(backend.app.logger, 'exception'))
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            stack.enter_context(
                patch.object(open_api.genomic.SubjectsAPI, 'get',
                             return_value=({'samples': [genomic_row]}, 200)))
            stack.enter_context(
                patch.object(open_api.vdjbase.SamplesApi, 'get',
                             return_value=({'samples': [airrseq_row]}, 200)))

            responses = [(self.client.get('/api/v1/genomic/subjects/Example/IGH'), 'id'),
                         (self.client.get('/api/v1/airrseq/subjects/Example/IGH'), 'subject_identifier')]

        for response, field in responses:
            with self.subTest(field=field):
                self.assertEqual(response.status_code, 500)
                payload = response.get_json(force=True)
                self.assertIn('Invalid response data', payload['message'])
                self.assertIn(field, payload['message'])
        self.assertEqual(log.call_count, 0)

    def test_valid_requests_are_unchanged(self):
        provider = SimpleNamespace(binomial='Example species', taxid='NCBITAXON:9606', created=datetime(2024, 1, 1))
        genomic_rows = {'samples': [{'sample_id': 'S1', 'study_name': 'Study', 'sample_name': 'Subject_IGH_01',
                                     'dataset': 'IGH'}]}
        airrseq_rows = {'samples': [{'sample_id': 'S1', 'study_id': 'Study', 'sample_name': 'Subject_IGH_01',
                                     'subject_id': 'SUBJ001', 'dataset': 'IGH'}]}

        with contextlib.ExitStack() as stack:
            stack.enter_context(patch.object(open_api, 'genomic_dbs', {'Example': {'IGH': provider}}))
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            stack.enter_context(
                patch.object(open_api.genomic.SubjectsAPI, 'get', return_value=(genomic_rows, 200)))
            stack.enter_context(
                patch.object(open_api.vdjbase.SamplesApi, 'get', return_value=(airrseq_rows, 200)))

            species = self.client.get('/api/v1/genomic/species')
            datasets = self.client.get('/api/v1/genomic/datasets/Example%20species')
            subjects = [(self.client.get('/api/v1/genomic/subjects/Example/IGH'), 'Subject_IGH_01'),
                        (self.client.get('/api/v1/airrseq/subjects/Example/IGH'), 'S1')]

        self.assertEqual(species.status_code, 200)
        self.assertEqual(species.get_json(force=True), {'species': [{'id': 'NCBITAXON:9606',
                                                                    'label': 'Example species'}]})

        self.assertEqual(datasets.status_code, 200)
        dataset = datasets.get_json(force=True)['datasets'][0]
        self.assertEqual(dataset['locus'], 'IGH')
        self.assertEqual(dataset['dataset'], 'IGH')

        # Each branch maps its own client rows onto SubjectDataset: the genomic side keys
        # identifiers off sample_name, the airrseq side off sample_id.
        for response, sample_identifier in subjects:
            self.assertEqual(response.status_code, 200)
            entry = response.get_json(force=True)['subject_datasets'][0]
            self.assertEqual(entry['sample_identifier'], sample_identifier)
            self.assertEqual(entry['study_name'], 'Study')
            self.assertEqual(entry['dataset'], 'IGH')


if __name__ == '__main__':
    unittest.main()
