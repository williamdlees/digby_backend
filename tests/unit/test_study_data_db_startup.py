"""Regression tests for study-data schema top-ups."""

from contextlib import closing
import sqlite3
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from sqlalchemy import inspect

from db import vdjbase_db


class StudyDataStartupTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        db_dir = self.root / 'Human' / 'IGH'
        db_dir.mkdir(parents=True)
        self.path = db_dir / 'db.sqlite3'
        with closing(sqlite3.connect(str(self.path))) as conn:
            with conn:
                conn.execute(
                    'CREATE TABLE details (id INTEGER PRIMARY KEY, dbtype TEXT, species TEXT, '
                    'locus TEXT, created_on DATETIME, created_by TEXT, software_commit_id TEXT, '
                    'software_branch TEXT)'
                )
                conn.execute('CREATE TABLE SaMpLe (id INTEGER PRIMARY KEY, marker TEXT)')
                conn.execute("INSERT INTO SaMpLe VALUES (1, 'kept')")

    def start(self):
        original_provider = vdjbase_db.ContentProvider

        def create_provider(path, description):
            provider = original_provider(path, description)
            self.addCleanup(provider.close)
            self.addCleanup(provider.close_session)
            return provider

        with patch.object(vdjbase_db, 'ContentProvider', side_effect=create_provider):
            return vdjbase_db.study_data_db_init(str(self.root))['Human']['IGH']

    def test_sample_without_allele_is_topped_up(self):
        provider = self.start()

        inspector = inspect(provider.db)
        self.assertNotIn('allele', {name.lower() for name in inspector.get_table_names()})
        self.assertEqual(
            {column['name'] for column in inspector.get_columns('Sample')},
            {'id', 'marker', 'asc_genotype'},
        )
        with closing(sqlite3.connect(str(self.path))) as conn:
            self.assertEqual(conn.execute('SELECT id, marker FROM Sample').fetchall(), [(1, 'kept')])

    def test_existing_allele_is_topped_up(self):
        with closing(sqlite3.connect(str(self.path))) as conn:
            with conn:
                conn.execute('CREATE TABLE aLlElE (id INTEGER PRIMARY KEY, marker TEXT)')
                conn.execute("INSERT INTO aLlElE VALUES (1, 'kept')")

        provider = self.start()

        self.assertEqual(
            {column['name'] for column in inspect(provider.db).get_columns('Allele')},
            {'id', 'marker', 'asc', 'asc_inferred'},
        )
        with closing(sqlite3.connect(str(self.path))) as conn:
            self.assertEqual(conn.execute('SELECT id, marker FROM Allele').fetchall(), [(1, 'kept')])


if __name__ == '__main__':
    unittest.main()
