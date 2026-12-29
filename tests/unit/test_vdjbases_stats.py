import unittest
from unittest.mock import patch

from sqlalchemy import create_engine, text
from sqlalchemy.exc import OperationalError
from sqlalchemy.orm import sessionmaker

from tests.support import load_app

backend = load_app()

from api.vdjbase import vdjbase  # noqa: E402


class SampleDatabase:

    def __init__(self, count):
        self.engine = create_engine('sqlite:///:memory:')
        with self.engine.begin() as conn:
            conn.execute(text('CREATE TABLE sample (id INTEGER PRIMARY KEY)'))
            for sample_id in range(count):
                conn.execute(text('INSERT INTO sample (id) VALUES (:sid)'), {'sid': sample_id + 1})
        self.session = sessionmaker(bind=self.engine)()

    def get_session(self):
        return self.session

    def close(self):
        self.session.close()
        self.engine.dispose()


class VdjBasesStatsTests(unittest.TestCase):

    def setUp(self):
        self.databases = []
        self.client = backend.app.test_client()
        self.config = patch.dict(backend.app.config, JWT_USER='', JWT_PASSWORD='', TESTING=True)
        self.config.start()
        self.addCleanup(self.config.stop)
        self.addCleanup(self.close_databases)

    def database(self, count):
        db = SampleDatabase(count)
        self.databases.append(db)
        return db

    def close_databases(self):
        for db in self.databases:
            db.close()

    def get_stats(self, repertoires, genomic):
        with patch.object(vdjbase, 'vdjbase_dbs', repertoires), \
                patch.object(vdjbase, 'genomic_dbs', genomic):
            return self.client.get('/api/repseq/vdjbases_stats')

    def test_counts_all_databases_and_deduplicates_species(self):
        repertoires = {
            'Human': {
                'IGH': self.database(3),
                'IGK': self.database(2)
            },
            'Mouse': {
                'IGH': self.database(1)
            },
        }
        genomic = {
            'Human': {
                'IGH': self.database(4),
                'IGK': self.database(0)
            },
            'Macaque': {
                'IGH': self.database(2)
            },
        }
        response = self.get_stats(repertoires, genomic)
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.get_json(), {
            'total_species': 3,
            'annotated_repertoires': 6,
            'annotated_genomic_loci': 6,
        })

    def test_empty_databases(self):
        response = self.get_stats({}, {})
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.get_json(), {
            'total_species': 0,
            'annotated_repertoires': 0,
            'annotated_genomic_loci': 0,
        })

    def test_database_errors_are_not_reported_as_zero(self):
        db = self.database(0)
        db.session.close()
        db.engine.dispose()
        with self.assertRaises(OperationalError):
            self.get_stats({'Human': {'IGH': db}}, {})

    def test_requires_authentication_when_protected(self):
        with patch.dict(backend.app.config, JWT_USER='user', JWT_PASSWORD='password'):
            response = self.get_stats({}, {})
        self.assertEqual(response.status_code, 403)


if __name__ == '__main__':
    unittest.main()
