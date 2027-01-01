"""API v1 declares its success bodies as application/json (issue #126).

Issue #114 gave the *error* envelopes the ``application/json`` content type they were
missing, but the success bodies on the same routes carried the same defect: every
response built as ``<model>.model_dump_json()`` returns a JSON *string*, which Flask
declares ``text/html``. So API v1 answered a client with two content types for two
kinds of JSON document. The two metadata routes were already correct because they
serialize through ``custom_jsonify``; the species, datasets, subject-datasets and both
genotype routes were not.

The changed routes now wrap their ``model_dump_json()`` bytes in an explicit
``application/json`` response instead. Routing them through ``custom_jsonify`` would
have re-encoded the documents -- ``json.dumps`` with ``indent=4`` and the encoder's own
enum/date handling -- which changes the body, and issue #126 requires the body to stay
exactly what it was, with only the declared content type moving. This module pins that:

* Every success path in the namespace -- all seven route groups on both dataset types --
  answers 200 with ``application/json``, and a body that parses as JSON without
  ``force=True``.
* The five changed route groups keep their document bytes on both dataset types: the raw
  body equals exactly what ``model_dump_json()`` served before the change, reconstructed
  here from the rules in ``api_v1/open_api.py`` rather than from a run of whatever it
  produced.
* The two metadata routes, which already used ``custom_jsonify``, keep their body too:
  the raw body equals ``custom_jsonify`` applied to the document the route's rules
  build, so neither the encoding nor the content type can drift silently.
* The error envelopes keep the ``application/json`` typing #114 landed: a rejected
  dataset type on every route group answers the single-key ``{"message": ...}``
  envelope, declared JSON. The validation handler is untouched by this change and is
  pinned by ``test_open_api_error_content_type.py``.

Only external boundaries are mocked -- the species/dataset registry, the species lookup
and the client API classes -- so routing, model construction and serialization all run
for real, with no production data or credentials.
"""

import contextlib
from datetime import datetime
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from tests.support import load_app

backend = load_app()

from api_v1 import open_api  # noqa: E402
from schema.models import (AllSamplesMetadataResponse, AllSubjectsGenotypeResponse,  # noqa: E402
                           Dataset, DatasetsResponse, GenotypeClassListItem, GenotypeSet, Ontology,
                           SampleMetadataResponse, SpeciesResponse, SubjectDataset, SubjectDatasetResponse)  # noqa: E402
from tests.unit.test_sample_metadata_assembly import metadata_row  # noqa: E402

SCIENTIFIC_NAME = 'Homo sapiens'
SCIENTIFIC_NAME_IN_URL = 'Homo%20sapiens'
INVALID_TYPE = 'metagenomics'

DATASET_TYPE_NOT_VALID = 'dataset type not valid'
INVALID_DATASET_TYPE = 'invalid dataset type'

JSON = 'application/json'

#: The registry timestamp the datasets route copies onto every ``Dataset`` document.
CREATED = datetime(2024, 1, 1)

#: One sample row per dataset type, as the subject-list clients return them.
GENOMIC_ROW = {'sample_id': 'S1', 'study_name': 'Study', 'sample_name': 'Subject_IGH_01', 'dataset': 'IGH'}
AIRRSEQ_ROW = {'sample_id': 'S1', 'study_id': 'Study', 'sample_name': 'Subject_IGH_01',
               'subject_id': 'SUBJ001', 'dataset': 'IGH'}

#: One GenotypeSet document as the genotype clients return it, and the all-subjects
#: rows that wrap it with a subject name.
GENOTYPE_SET = {'receptor_genotype_set_id': 'GSET001',
                'genotype_class_list': [{'receptor_genotype_id': 'RG001', 'locus': 'IGH'}]}
ALL_SUBJECTS_ROWS = [{'subject_name': 'S1', 'GenotypeSet': GENOTYPE_SET}]


class SuccessContentTypeTests(unittest.TestCase):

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
        provider = SimpleNamespace(binomial=SCIENTIFIC_NAME, taxid='NCBITAXON:9606', created=CREATED)
        return {'Example': {'IGH': provider}}

    def success_requests(self):
        """Issue one request per API v1 success path, with only external boundaries mocked.

        Returns (route label, response) pairs in a fixed order: every route group on every
        dataset type it serves, including the two genotype and metadata client branches.
        """
        with contextlib.ExitStack() as stack:
            stack.enter_context(patch.object(open_api, 'genomic_dbs', self.registry()))
            stack.enter_context(patch.object(open_api, 'vdjbase_dbs', self.registry()))
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            stack.enter_context(patch.object(open_api.genomic.SubjectsAPI, 'get',
                                             return_value=({'samples': [GENOMIC_ROW]}, 200)))
            stack.enter_context(patch.object(open_api.vdjbase.SamplesApi, 'get',
                                             return_value=({'samples': [AIRRSEQ_ROW]}, 200)))
            for api_class in (open_api.genomic.GenotypeApi, open_api.vdjbase.GenotypeApi):
                stack.enter_context(patch.object(api_class, 'get',
                                                 return_value=({'GenotypeSet': GENOTYPE_SET}, 200)))
            for api_class in (open_api.genomic.AllSubjectsGenotypeApi, open_api.vdjbase.AllSubjectsGenotypeApi):
                stack.enter_context(patch.object(api_class, 'get',
                                                 return_value=(ALL_SUBJECTS_ROWS, 200)))
            stack.enter_context(patch.object(open_api.genomic.SubjectInfoApi, 'get',
                                             return_value=(metadata_row(), 200)))
            stack.enter_context(patch.object(open_api.vdjbase.SampleInfoApi, 'get',
                                             return_value=(metadata_row(), 200)))
            for api_class in (open_api.genomic.AllSamplesInfoApi, open_api.vdjbase.AllSamplesInfoApi):
                stack.enter_context(patch.object(api_class, 'get',
                                                 return_value=([metadata_row()], 200)))

            return [
                ('species-genomic', self.client.get('/api/v1/genomic/species')),
                ('species-airrseq', self.client.get('/api/v1/airrseq/species')),
                ('datasets-genomic', self.client.get(f'/api/v1/genomic/datasets/{SCIENTIFIC_NAME_IN_URL}')),
                ('datasets-airrseq', self.client.get(f'/api/v1/airrseq/datasets/{SCIENTIFIC_NAME_IN_URL}')),
                ('subjects-genomic', self.client.get('/api/v1/genomic/subjects/Example/IGH')),
                ('subjects-airrseq', self.client.get('/api/v1/airrseq/subjects/Example/IGH')),
                ('genotype-genomic', self.client.get('/api/v1/genomic/subject_genotype/Example/S1')),
                ('genotype-airrseq', self.client.get('/api/v1/airrseq/subject_genotype/Example/S1')),
                ('all-subjects-genotype-genomic', self.client.get('/api/v1/genomic/all_subjects_genotype/Example')),
                ('all-subjects-genotype-airrseq', self.client.get('/api/v1/airrseq/all_subjects_genotype/Example')),
                ('sample-metadata-genomic', self.client.get('/api/v1/genomic/sample_metadata/Example/IGH/Subject_IGH_01')),
                ('sample-metadata-airrseq', self.client.get('/api/v1/airrseq/sample_metadata/Example/IGH/Subject_IGH_01')),
                ('all-samples-metadata-genomic', self.client.get('/api/v1/genomic/all_samples_metadata/Example/IGH')),
                ('all-samples-metadata-airrseq', self.client.get('/api/v1/airrseq/all_samples_metadata/Example/IGH')),
            ]

    def test_success_bodies_declare_json(self):
        # Issue #126: every successful JSON document the namespace serves is declared
        # application/json. A bare ``model_dump_json()`` string used to be declared
        # text/html, so the content-type assertion is the one that fails before the fix.
        for label, response in self.success_requests():
            with self.subTest(route=label):
                self.assertEqual(response.status_code, 200)
                self.assertEqual(response.mimetype, JSON,
                                 f'{response.request.path} declared {response.mimetype}')
                # No force=True: a body Flask declared as something other than JSON
                # must fail here rather than parse leniently.
                self.assertIsInstance(response.get_json(), dict)

    def test_changed_routes_keep_their_document_bytes(self):
        # Only the content type moved on the five changed route groups, so each raw body
        # must equal exactly the ``model_dump_json()`` output the rules in open_api.py
        # describe -- reconstructed from the mocked client data, not from a run of the
        # response.
        # Both dataset types read the same registry shape here, so the species and
        # datasets documents are identical across the two branches.
        species_document = SpeciesResponse(
            species=[Ontology(id='NCBITAXON:9606', label=SCIENTIFIC_NAME)]).model_dump_json()
        datasets_document = DatasetsResponse(
            datasets=[Dataset(dataset='IGH', locus='IGH', revision_date=CREATED)]).model_dump_json()
        expected = {
            'species-genomic': species_document,
            'species-airrseq': species_document,
            'datasets-genomic': datasets_document,
            'datasets-airrseq': datasets_document,
            # The genomic branch derives the subject identifier by stripping the last
            # underscore-separated segment of the sample name: 'Subject_IGH_01' -> 'Subject_IGH'.
            'subjects-genomic': SubjectDatasetResponse(subject_datasets=[SubjectDataset(
                id='S1', study_name='Study', subject_identifier='Subject_IGH',
                sample_identifier='Subject_IGH_01', dataset='IGH')]).model_dump_json(),
            'subjects-airrseq': SubjectDatasetResponse(subject_datasets=[SubjectDataset(
                id='Subject_IGH_01', study_name='Study', subject_identifier='SUBJ001',
                sample_identifier='S1', dataset='IGH')]).model_dump_json(),
            'genotype-genomic': GenotypeSet(**GENOTYPE_SET).model_dump_json(),
            'genotype-airrseq': GenotypeSet(**GENOTYPE_SET).model_dump_json(),
            'all-subjects-genotype-genomic': AllSubjectsGenotypeResponse(genotype_class_list=[
                GenotypeClassListItem(subject_name='S1', genotypeSet=GenotypeSet(**GENOTYPE_SET))]).model_dump_json(),
            'all-subjects-genotype-airrseq': AllSubjectsGenotypeResponse(genotype_class_list=[
                GenotypeClassListItem(subject_name='S1', genotypeSet=GenotypeSet(**GENOTYPE_SET))]).model_dump_json(),
        }

        for label, response in self.success_requests():
            if label not in expected:
                continue
            with self.subTest(route=label):
                self.assertEqual(response.get_data(as_text=True), expected[label])

    def test_metadata_routes_keep_their_custom_jsonify_body(self):
        # The two metadata routes already serialized through custom_jsonify, so their
        # content type was never wrong -- and their bodies must not move either. The
        # expected bytes are custom_jsonify applied to the document the route's rules
        # build, which pins both the encoder path (json.dumps with indent=4) and the
        # document, so a drift to a compact encoding fails here.
        repertoire = open_api.create_repertoire_obj(metadata_row())
        expected = {
            'sample-metadata-genomic': open_api.custom_jsonify(
                SampleMetadataResponse(Repertoire=repertoire).model_dump(by_alias=True)).get_data(as_text=True),
            'sample-metadata-airrseq': open_api.custom_jsonify(
                SampleMetadataResponse(Repertoire=repertoire).model_dump(by_alias=True)).get_data(as_text=True),
            'all-samples-metadata-genomic': open_api.custom_jsonify(
                AllSamplesMetadataResponse(Repertoire=[repertoire]).model_dump(by_alias=True)).get_data(as_text=True),
            'all-samples-metadata-airrseq': open_api.custom_jsonify(
                AllSamplesMetadataResponse(Repertoire=[repertoire]).model_dump(by_alias=True)).get_data(as_text=True),
        }

        for label, response in self.success_requests():
            if label not in expected:
                continue
            with self.subTest(route=label):
                self.assertEqual(response.get_data(as_text=True), expected[label])


class DatasetTypeRejectionTests(unittest.TestCase):
    """The #114 error typing survives the success-path change on every route group."""

    def setUp(self):
        self.client = backend.app.test_client()
        config = patch.dict(backend.app.config, JWT_USER='', JWT_PASSWORD='', TESTING=True)
        config.start()
        self.addCleanup(config.stop)

    def test_rejected_input_envelopes_declare_json(self):
        # Every route group validates the dataset type before any client work, so one
        # rejected request per group needs only the species lookup to resolve. The
        # envelope is the same single-key {"message": ...} document #114 landed.
        with contextlib.ExitStack() as stack:
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            responses = [
                (self.client.get(f'/api/v1/{INVALID_TYPE}/species'), 400, DATASET_TYPE_NOT_VALID),
                (self.client.get(f'/api/v1/{INVALID_TYPE}/datasets/{SCIENTIFIC_NAME_IN_URL}'),
                 400, DATASET_TYPE_NOT_VALID),
                (self.client.get(f'/api/v1/{INVALID_TYPE}/subjects/Example/IGH'), 400, DATASET_TYPE_NOT_VALID),
                (self.client.get(f'/api/v1/{INVALID_TYPE}/subject_genotype/Example/S1'),
                 400, DATASET_TYPE_NOT_VALID),
                (self.client.get(f'/api/v1/{INVALID_TYPE}/all_subjects_genotype/Example'),
                 400, INVALID_DATASET_TYPE),
                (self.client.get(f'/api/v1/{INVALID_TYPE}/sample_metadata/Example/IGH/S1'),
                 400, DATASET_TYPE_NOT_VALID),
                (self.client.get(f'/api/v1/{INVALID_TYPE}/all_samples_metadata/Example/IGH'),
                 400, DATASET_TYPE_NOT_VALID),
            ]

        for response, status_code, message in responses:
            with self.subTest(url=response.request.path):
                self.assertEqual(response.status_code, status_code)
                self.assertEqual(response.mimetype, JSON,
                                 f'{response.request.path} declared {response.mimetype}')
                # No force=True: the #114 contract requires the envelope to be declared JSON.
                payload = response.get_json()
                self.assertEqual(list(payload), ['message'])
                self.assertEqual(payload['message'], message)


if __name__ == '__main__':
    unittest.main()
