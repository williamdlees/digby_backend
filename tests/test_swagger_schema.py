import unittest
from unittest.mock import Mock, patch


with patch('db.vdjbase_db.study_data_db_init', return_value={}), \
        patch('db.madc.madc_init', return_value={}):
    import app as backend


class SwaggerQueryParametersTests(unittest.TestCase):
    def test_query_parameters_are_exposed(self):
        expected = {
            '/qtl/usage_summary/{species}': {'project'},
            '/qtl/gene_summary/{species}/{locus}': {'project'},
            '/qtl/pairing_variants/{species}/{locus}': {'project', 'conditional', 'limit'},
            '/qtl/pairing/{species}/{locus}/{variant}': {'project', 'conditional'},
            '/qtl/region/{species}/{locus}/{variant}': {'project', 'window', 'start', 'end', 'asc'},
            '/refbook/asc_tree/{species}/{locus}/{asc}': {'sources', 'alleles'},
            '/refbook/sunburst/{species}/{locus}': {'sources'},
        }
        response = backend.app.test_client().get('/api/swagger.json')
        self.assertEqual(response.status_code, 200)
        paths = response.get_json()['paths']
        for path, names in expected.items():
            with self.subTest(path=path):
                params = paths[path]['get'].get('parameters', [])
                self.assertTrue(names <= {p['name'] for p in params if p['in'] == 'query'})

        for path in ('/qtl/pairing_variants/{species}/{locus}',
                     '/qtl/pairing/{species}/{locus}/{variant}'):
            with self.subTest(path=path, parameter='conditional'):
                params = paths[path]['get']['parameters']
                conditional = next(p for p in params if p['name'] == 'conditional')
                self.assertTrue(conditional['required'])
                self.assertEqual(set(conditional['enum']), {'P(J|D)', 'P(D|J)'})

    def test_operation_ids_and_top_level_responses(self):
        response = backend.app.test_client().get('/api/swagger.json')
        self.assertEqual(response.status_code, 200)
        paths = response.get_json()['paths']
        operation_ids = []
        for path, item in paths.items():
            for method in ('get', 'post', 'put', 'patch', 'delete'):
                if method not in item:
                    continue
                with self.subTest(path=path, method=method):
                    operation = item[method]
                    operation_ids.append(operation['operationId'])
                    self.assertTrue(operation['operationId'].startswith(path.split('/')[1] + '_'))
                    self.assertIn('schema', operation['responses']['200'])
        self.assertEqual(len(operation_ids), len(set(operation_ids)))

        def schema(path, status='200'):
            return paths[path]['get']['responses'][status]['schema']

        self.assertEqual(schema('/genomic/species')['type'], 'array')
        self.assertEqual(schema('/qtl/ascs/{species}/{locus}')['type'], 'object')
        self.assertEqual(schema('/repseq/download_study_script/{species}/{study_id}/{dataset}')['type'],
                         'file')
        self.assertEqual(schema('/repseq/sequences/{species}/{dataset}'), {})
        self.assertEqual(schema('/repseq/genotype/{species}/{subject_name}')['type'], 'object')
        self.assertIn('404', paths['/repseq/genotype/{species}/{subject_name}']['get']['responses'])
        self.assertIn('401', paths['/system/refresh']['get']['responses'])

    def test_representative_response_types(self):
        from api.vdjbase import vdjbase

        client = backend.app.test_client()
        with patch.dict(backend.app.config, JWT_USER='', JWT_PASSWORD=''), \
                patch.object(vdjbase, 'vdjbase_dbs', {'Test': {'IGH': Mock()}}), \
                patch.object(vdjbase, 'single_genotype', return_value={'sample': 'example'}), \
                patch.object(vdjbase, 'study_genotype_files', return_value=['sample.tsv']), \
                patch.object(vdjbase, 'existing_sample_files',
                             return_value=[('https://example.org/sample.tsv', 'sample.tsv')]):
            self.assertIsInstance(client.get('/api/genomic/species').get_json(), list)
            self.assertIsInstance(client.get('/api/qtl/species_and_loci').get_json(), dict)
            self.assertEqual(client.get('/api/repseq/sequences/NoSuchSpecies/IGH').get_json(), [])
            genotype = client.get('/api/repseq/genotype/Test/example')
            self.assertEqual(genotype.status_code, 200)
            self.assertEqual(genotype.get_json(), {
                'GenotypeSet': {
                    'receptor_genotype_set_id': 'Tigger_genotype_set_example',
                    'genotype_class_list': [{'sample': 'example'}],
                },
            })
            self.assertEqual(client.get('/api/repseq/genotype/NoSuchSpecies/example').status_code, 404)
            download = client.get('/api/repseq/download_study_genotypes/Test/P1/IGH')
            self.assertEqual(download.status_code, 200)
            self.assertEqual(download.mimetype, 'text/plain')
            self.assertIn(b'sample.tsv', download.data)

    def test_repseq_genotype_missing_subject(self):
        from api.vdjbase import vdjbase

        with patch.dict(backend.app.config, JWT_USER='', JWT_PASSWORD=''), \
                patch.object(vdjbase, 'vdjbase_dbs', {'Test': {'IGH': Mock()}}), \
                patch.object(vdjbase, 'single_genotype', return_value=None):
            response = backend.app.test_client().get('/api/repseq/genotype/Test/missing')
        self.assertEqual(response.status_code, 404)


if __name__ == '__main__':
    unittest.main()
