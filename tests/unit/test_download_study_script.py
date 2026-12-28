"""The study download-script responses stay byte-for-byte correct and warning-free.

Issue #70: ``study_script`` passed the pre-Flask-2.2 ``attachment_filename`` argument to
``send_file``, so every study download script response emitted a DeprecationWarning on the
pinned stack. These tests assert the public contract (status, Content-Disposition, filename,
script body) and that no Flask deprecation about the renamed parameter reaches request handlers.
"""

import os
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
import warnings
from unittest.mock import patch

from tests.support import load_app

backend = load_app()

from api.vdjbase import vdjbase  # noqa: E402


class StudyScriptTests(unittest.TestCase):

    def setUp(self):
        self.client = backend.app.test_client()
        config = patch.dict(backend.app.config, JWT_USER='', JWT_PASSWORD='', TESTING=True)
        config.start()
        self.addCleanup(config.stop)

    def script_response(self):
        """Run a real GET through the download-study-script endpoint."""
        databases = {'Human': {'IGH': SimpleNamespace(taxid=1)}}
        madc_index = {1: {'IGH': {'R01': {'study_id': 'P0'}, 'R02': {'study_id': 'P1'}}}}
        with patch.object(vdjbase, 'vdjbase_dbs', databases), \
                patch.object(vdjbase, 'madc_index', madc_index):
            return self.client.get('/api/repseq/download_study_script/Human/P0/IGH')

    def assertScriptResponseIsUnchanged(self, response, expected_filename, expected_line):
        """Assert status 200, attachment disposition with the given filename and script body."""
        self.assertEqual(response.status_code, 200)
        disposition = response.headers.get('Content-Disposition', '')
        self.assertIn('attachment', disposition)
        self.assertIn(expected_filename, disposition)
        body = response.data.decode('utf-8')
        self.assertTrue(body.startswith('# Download script for study '), body)
        self.assertIn(expected_line, body)

    def test_endpoint_response_contract(self):
        """The endpoint still serves the same status, filename and curl line."""
        response = self.script_response()
        self.assertScriptResponseIsUnchanged(
            response, 'P0_IGH_download.sh',
            'curl -w "HTTP code: %{response_code}" '
            'https://madc.vdjbase.org/airr/v1/rearrangement/R01 > P0_IGH_R01.tsv.gz')

    def test_endpoint_emits_no_attachment_filename_deprecation(self):
        """The renamed parameter must not surface as a Flask deprecation warning."""
        with patch.object(vdjbase, 'vdjbase_dbs', {'Human': {'IGH': SimpleNamespace(taxid=1)}}), \
                patch.object(vdjbase, 'madc_index', {1: {'IGH': {'R01': {'study_id': 'P0'}}}}):
            with warnings.catch_warnings(record=True) as captured:
                warnings.simplefilter('always')
                response = self.client.get('/api/repseq/download_study_script/Human/P0/IGH')
        self.assertEqual(response.status_code, 200)
        renamed = [w for w in captured if 'attachment_filename' in str(w.message)]
        self.assertFalse(renamed, 'still passes the removed attachment_filename parameter')

    def test_study_file_script_endpoint_contract(self):
        """The genotype-file download endpoint returns unchanged content and filename.

        Exercises the real route, ``existing_sample_files`` file existence checks and
        ``study_script``; only the sample list from the database query is stubbed.
        """
        with TemporaryDirectory() as sample_dir:
            path = os.path.join(sample_dir, 'Human', 'IGH', 'genotypes', 'S01.tsv')
            os.makedirs(os.path.dirname(path), exist_ok=True)
            with open(path, 'w', encoding='utf-8') as handle:
                handle.write('tab\n')
            databases = {'Human': {'IGH': SimpleNamespace(get_session=lambda: None)}}
            with patch.object(vdjbase, 'vdjbase_dbs', databases), \
                    patch.object(vdjbase, 'VDJBASE_SAMPLE_PATH', sample_dir), \
                    patch.object(vdjbase, 'study_genotype_files', lambda _, __: ['samples/genotypes/S01.tsv']):
                response = self.client.get('/api/repseq/download_study_genotypes/Human/P0/IGH')
        self.assertScriptResponseIsUnchanged(
            response, 'P0_IGH_genotypes_download.sh',
            '/static/study_data/VDJbase/samples/Human/IGH/genotypes/S01.tsv > S01.tsv')


if __name__ == '__main__':
    unittest.main()
