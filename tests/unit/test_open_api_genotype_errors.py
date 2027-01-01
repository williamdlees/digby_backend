"""The api_v1 genotype routes answer unexpected failures with the stable error envelope (issue #115).

Issue #79 gave the sample-metadata routes a stable-error contract and #83 extended it to the
species/datasets/subject-dataset handlers, but the two genotype routes -- ``get_sample_genotype``
and ``get_all_subjects_genotype`` -- never received one. A failure inside ``GenotypeApi.get``,
``AllSubjectsGenotypeApi.get`` or the assembly that follows escaped the view uncaught: the
api_v1 namespace has no Flask error handler, so in production those failures reached Werkzeug's
default HTML 500 with nothing logged server-side, while every sibling route answered JSON 500
with a logged stable message.

Both routes now carry the same generic handler: ``ValidationError`` keeps re-raising to
``handle_model_validation_errors``, and every other exception is logged server-side and answered
with the route's stable message. This module pins that contract:

* An unexpected failure inside the client call or the assembly produces the route's stable
  message, declares ``application/json`` (the #114 envelope), carries no offending value into
  the response body, and logs once per failed request.
* Model validation failures keep reaching ``handle_model_validation_errors``, which answers
  with detailed field messages rather than the generic stable message, and writes no exception
  log of its own.
* The explicit 4xx responses are unchanged: a client that reports no genotype still answers
  the same stable 400, and valid requests keep their documents on both dataset types.

Only external boundaries are mocked -- the species registry lookup and the client API classes
-- so routing, model construction and serialization all run for real, with no production data
or credentials. Expected values come from the rules in ``api_v1/open_api.py`` rather than from
a run of whatever it produced, and each test names the rule it pins.
"""

import contextlib
import unittest
from unittest.mock import patch

from tests.support import load_app

backend = load_app()

from api_v1 import open_api  # noqa: E402

#: A value that only ever appears inside exception text, so a response body containing it
#: is proof the handler echoed ``str(e)`` rather than answering with the stable message.
SECRET = 'PATIENT-9999'
SECRET_ERROR = f"could not convert '{SECRET}' to str"

GENOTYPE_STABLE_MESSAGE = 'Unable to read genotype'
ALL_SUBJECTS_STABLE_MESSAGE = 'Unable to list subject genotypes'
SUBJECT_NOT_FOUND = 'Subject not found'

JSON = 'application/json'

#: The four requests the contract covers: both genotype routes on both dataset types. Each
#: entry is (path, stable message, server-side log message) in request order.
COVERED_REQUESTS = [
    ('/api/v1/genomic/subject_genotype/Example/S1', GENOTYPE_STABLE_MESSAGE,
     'Error reading the genotype'),
    ('/api/v1/airrseq/subject_genotype/Example/S1', GENOTYPE_STABLE_MESSAGE,
     'Error reading the genotype'),
    ('/api/v1/genomic/all_subjects_genotype/Example', ALL_SUBJECTS_STABLE_MESSAGE,
     'Error listing subject genotypes'),
    ('/api/v1/airrseq/all_subjects_genotype/Example', ALL_SUBJECTS_STABLE_MESSAGE,
     'Error listing subject genotypes'),
]

#: The genotype client classes both routes branch on, genomic side first per dataset type.
SINGLE_CLIENTS = (open_api.genomic.GenotypeApi, open_api.vdjbase.GenotypeApi)
ALL_SUBJECTS_CLIENTS = (open_api.genomic.AllSubjectsGenotypeApi, open_api.vdjbase.AllSubjectsGenotypeApi)
CLIENT_CLASSES = SINGLE_CLIENTS + ALL_SUBJECTS_CLIENTS


def genotype_set():
    """One GenotypeSet document as the genotype clients return it."""
    return {
        'receptor_genotype_set_id': 'GSET001',
        'genotype_class_list': [{'receptor_genotype_id': 'RG001', 'locus': 'IGH'}],
    }


def all_subjects_rows():
    """One all-subjects client response: a single subject and its GenotypeSet."""
    return [{'subject_name': 'S1', 'GenotypeSet': genotype_set()}]


class GenotypeErrorEnvelopeTests(unittest.TestCase):

    def setUp(self):
        self.client = backend.app.test_client()
        # These routes are JWT protected and the unit configuration carries empty credentials,
        # which the guard accepts. Patched anyway so this suite never depends on a config file.
        config = patch.dict(backend.app.config, JWT_USER='', JWT_PASSWORD='')
        config.start()
        self.addCleanup(config.stop)

    def assert_generic_failure(self, response, stable_message):
        """Assert one unexpected failure obeys the #79 contract."""
        self.assertEqual(response.status_code, 500)
        self.assertEqual(response.mimetype, JSON)
        # No force=True: the #114 contract requires the envelope to be declared JSON, and a
        # body Flask declared as something other than JSON must fail here.
        payload = response.get_json()
        self.assertEqual(list(payload), ['message'])
        self.assertEqual(payload['message'], stable_message)
        self.assertNotIn(SECRET, response.get_data(as_text=True))

    def assert_logged(self, log, messages):
        """Assert the server-side exception logs, in order, and nothing else."""
        self.assertEqual([call.args[0] for call in log.mock_calls], messages)

    def test_client_failures_are_logged_without_disclosure(self):
        # Issue #115: a failure inside the genotype client -- on either dataset type and on
        # either route -- is now caught by the generic handler instead of escaping the view.
        with contextlib.ExitStack() as stack:
            log = stack.enter_context(patch.object(backend.app.logger, 'exception'))
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            for api_class in CLIENT_CLASSES:
                stack.enter_context(
                    patch.object(api_class, 'get', side_effect=RuntimeError(SECRET_ERROR)))

            responses = [self.client.get(path) for path, _, _ in COVERED_REQUESTS]

        for response, (path, stable_message, _) in zip(responses, COVERED_REQUESTS):
            with self.subTest(path=path):
                self.assert_generic_failure(response, stable_message)
        self.assert_logged(log, [message for _, _, message in COVERED_REQUESTS])

    def test_assembly_failures_are_logged_without_disclosure(self):
        # The handlers also cover the rows a client returned: model construction happens
        # inside the guarded block, so a failure while building the document -- on either
        # route -- must be answered with the stable message instead of escaping the view.
        with contextlib.ExitStack() as stack:
            log = stack.enter_context(patch.object(backend.app.logger, 'exception'))
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            for api_class in SINGLE_CLIENTS:
                stack.enter_context(patch.object(api_class, 'get',
                                                 return_value=({'GenotypeSet': genotype_set()}, 200)))
            for api_class in ALL_SUBJECTS_CLIENTS:
                stack.enter_context(patch.object(api_class, 'get',
                                                 return_value=(all_subjects_rows(), 200)))
            stack.enter_context(patch.object(open_api, 'GenotypeSet',
                                             side_effect=RuntimeError(SECRET_ERROR)))
            stack.enter_context(patch.object(open_api, 'GenotypeClassListItem',
                                             side_effect=RuntimeError(SECRET_ERROR)))

            responses = [self.client.get(path) for path, _, _ in COVERED_REQUESTS]

        for response, (path, stable_message, _) in zip(responses, COVERED_REQUESTS):
            with self.subTest(path=path):
                self.assert_generic_failure(response, stable_message)
        self.assert_logged(log, [message for _, _, message in COVERED_REQUESTS])

    def test_validation_failures_keep_their_detailed_message(self):
        # A validation failure is a documented client-data problem, not an unexpected one:
        # it must still reach handle_model_validation_errors rather than the generic
        # handler, so no server-side exception log is written for it.
        with contextlib.ExitStack() as stack:
            log = stack.enter_context(patch.object(backend.app.logger, 'exception'))
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            for api_class in SINGLE_CLIENTS:
                stack.enter_context(patch.object(api_class, 'get',
                                                 return_value=({'GenotypeSet': {}}, 200)))
            for api_class in ALL_SUBJECTS_CLIENTS:
                stack.enter_context(patch.object(
                    api_class, 'get',
                    return_value=([{'subject_name': 'S1', 'GenotypeSet': {}}], 200)))

            responses = [self.client.get(path) for path, _, _ in COVERED_REQUESTS]

        for response, (path, _, _) in zip(responses, COVERED_REQUESTS):
            with self.subTest(path=path):
                self.assertEqual(response.status_code, 500)
                payload = response.get_json(force=True)
                self.assertIn('Invalid response data', payload['message'])
                self.assertIn('receptor_genotype_set_id', payload['message'])
        self.assertEqual(log.call_count, 0)

    def test_valid_requests_are_unchanged(self):
        # Only the failure paths changed, so a valid request answers the same document as
        # before, on both routes and both dataset types.
        with contextlib.ExitStack() as stack:
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            for api_class in SINGLE_CLIENTS:
                stack.enter_context(patch.object(api_class, 'get',
                                                 return_value=({'GenotypeSet': genotype_set()}, 200)))
            for api_class in ALL_SUBJECTS_CLIENTS:
                stack.enter_context(patch.object(api_class, 'get',
                                                 return_value=(all_subjects_rows(), 200)))

            responses = [self.client.get(path) for path, _, _ in COVERED_REQUESTS]

        for response in responses[:2]:
            with self.subTest(path=response.request.path):
                self.assertEqual(response.status_code, 200)
                payload = response.get_json(force=True)
                self.assertEqual(payload['receptor_genotype_set_id'], 'GSET001')
                self.assertEqual(payload['genotype_class_list'][0]['receptor_genotype_id'], 'RG001')
                self.assertEqual(payload['genotype_class_list'][0]['locus'], 'IGH')

        for response in responses[2:]:
            with self.subTest(path=response.request.path):
                self.assertEqual(response.status_code, 200)
                entry = response.get_json(force=True)['genotype_class_list'][0]
                self.assertEqual(entry['subject_name'], 'S1')
                self.assertEqual(entry['genotypeSet']['receptor_genotype_set_id'], 'GSET001')
                self.assertEqual(entry['genotypeSet']['genotype_class_list'][0]['locus'], 'IGH')

    def test_missing_genotype_still_answers_400(self):
        # The explicit 4xx responses are unchanged by the new handlers: a client that
        # reports no genotype for the subject still answers the same stable 400, which
        # the generic handler must not turn into a 500.
        with contextlib.ExitStack() as stack:
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            for api_class in CLIENT_CLASSES:
                stack.enter_context(patch.object(api_class, 'get', return_value=(None, 404)))

            responses = [self.client.get(path) for path, _, _ in COVERED_REQUESTS]

        for response, (path, _, _) in zip(responses, COVERED_REQUESTS):
            with self.subTest(path=path):
                self.assertEqual(response.status_code, 400)
                self.assertEqual(response.get_json(force=True)['message'], SUBJECT_NOT_FOUND)


if __name__ == '__main__':
    unittest.main()
