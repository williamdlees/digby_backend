import unittest
from datetime import datetime
from types import SimpleNamespace
from unittest.mock import patch

from pydantic import ValidationError


with patch('db.vdjbase_db.study_data_db_init', return_value={}), \
        patch('db.madc.madc_init', return_value={}):
    import app as backend

from api_v1 import open_api
from schema.models import Dataset


class OpenApiValidationTests(unittest.TestCase):
    def setUp(self):
        self.client = backend.app.test_client()
        self.config = patch.dict(backend.app.config, JWT_USER='', JWT_PASSWORD='', TESTING=True)
        self.config.start()
        self.addCleanup(self.config.stop)

    def assert_validation_error(self, response, field):
        self.assertEqual(response.status_code, 500)
        self.assertEqual(response.mimetype, 'application/json')
        self.assertIn(field, response.get_json()['message'])

    def test_invalid_dataset_and_valid_dataset(self):
        provider = SimpleNamespace(binomial='Example species', created=datetime(2024, 1, 1))
        with patch.object(open_api, 'genomic_dbs', {'Example': {'BAD_LOCUS': provider}}):
            response = self.client.get('/api/v1/genomic/datasets/Example%20species')
            self.assert_validation_error(response, 'locus')
            self.assertNotIn('BAD_LOCUS', response.get_json()['message'])

        with patch.object(open_api, 'genomic_dbs', {'Example': {'IGH': provider}}):
            response = self.client.get('/api/v1/genomic/datasets/Example%20species')
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.get_json(force=True)['datasets'][0]['locus'], 'IGH')

    def test_invalid_species_ontology(self):
        provider = SimpleNamespace(binomial='Example species', taxid=123)
        with patch.object(open_api, 'genomic_dbs', {'Example': {'IGH': provider}}):
            self.assert_validation_error(self.client.get('/api/v1/genomic/species'), 'id')

    def test_invalid_genotype_models(self):
        with patch.object(open_api, 'common_lookup', return_value='Example'), \
                patch.object(open_api.genomic.GenotypeApi, 'get',
                             return_value=({'GenotypeSet': {}}, 200)), \
                patch.object(open_api.genomic.AllSubjectsGenotypeApi, 'get',
                             return_value=([{'subject_name': 'sample', 'GenotypeSet': {}}], 200)):
            self.assert_validation_error(
                self.client.get('/api/v1/genomic/subject_genotype/Example/sample'),
                'receptor_genotype_set_id')
            self.assert_validation_error(
                self.client.get('/api/v1/genomic/all_subjects_genotype/Example'),
                'receptor_genotype_set_id')

    def test_valid_genotype_is_unchanged(self):
        genotype = {'receptor_genotype_set_id': 'example', 'genotype_class_list': []}
        with patch.object(open_api, 'common_lookup', return_value='Example'), \
                patch.object(open_api.genomic.GenotypeApi, 'get',
                             return_value=({'GenotypeSet': genotype}, 200)):
            response = self.client.get('/api/v1/genomic/subject_genotype/Example/sample')
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.get_json(force=True), genotype)

    def test_invalid_subject_data_inside_existing_exception_handler(self):
        sample = {'sample_id': 123, 'study_name': 'Study', 'sample_name': 'Subject_1',
                  'dataset': 'IGH'}
        rep_sample = {'sample_id': 'sample', 'study_id': 'Study', 'sample_name': 'Subject_1',
                      'subject_id': 123, 'dataset': 'IGH'}
        with patch.object(open_api, 'common_lookup', return_value='Example'), \
                patch.object(open_api.genomic.SubjectsAPI, 'get',
                             return_value=({'samples': [sample]}, 200)), \
                patch.object(open_api.vdjbase.SamplesApi, 'get',
                             return_value=({'samples': [rep_sample]}, 200)):
            self.assert_validation_error(
                self.client.get('/api/v1/genomic/subjects/Example/IGH'), 'id')
            self.assert_validation_error(
                self.client.get('/api/v1/airrseq/subjects/Example/IGH'), 'subject_identifier')

    def test_invalid_nested_model_for_sample_metadata_routes(self):
        try:
            Dataset(locus='BAD_LOCUS')
        except ValidationError as error:
            validation_error = error

        with patch.object(open_api, 'common_lookup', return_value='Example'), \
                patch.object(open_api.vdjbase.SampleInfoApi, 'get', return_value=({'x': 1}, 200)), \
                patch.object(open_api.vdjbase.AllSamplesInfoApi, 'get',
                             return_value=([{'x': 1}], 200)), \
                patch.object(open_api, 'create_repertoire_obj', side_effect=validation_error):
            self.assert_validation_error(
                self.client.get('/api/v1/airrseq/sample_metadata/Example/IGH/sample'), 'locus')
            self.assert_validation_error(
                self.client.get('/api/v1/airrseq/all_samples_metadata/Example/IGH'), 'locus')

    def test_unrelated_errors_are_not_caught(self):
        provider = SimpleNamespace(binomial='Example species', taxid='valid')
        with patch.object(open_api, 'genomic_dbs', {'Example': {'IGH': provider}}), \
                patch.object(open_api, 'Ontology', side_effect=RuntimeError('unexpected')):
            with self.assertRaisesRegex(RuntimeError, 'unexpected'):
                self.client.get('/api/v1/genomic/species')

    def test_protected_endpoint_still_requires_authentication(self):
        with patch.dict(backend.app.config, JWT_USER='user', JWT_PASSWORD='password'):
            response = self.client.get('/api/v1/genomic/species')
        self.assertEqual(response.status_code, 403)


if __name__ == '__main__':
    unittest.main()
