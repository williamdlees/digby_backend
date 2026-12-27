import unittest
from unittest.mock import patch

from tests.support import load_app

backend = load_app()


class QtlProjectLinkTests(unittest.TestCase):
    def test_links_reach_available(self):
        from api.qtl import qtl

        config = '{"source_run": "r1", "article_url": "https://doi.org/10.1/x", "help_url": "javascript:alert(1)"}'
        catalogue = {'Human': [
            {'locus': 'IGK', 'project': 'P1', 'provider': None, 'studies': 1, 'links': qtl._links(config)},
            {'locus': 'IGL', 'project': 'P1', 'provider': None, 'studies': 1, 'links': {}},
            {'locus': 'IGK', 'project': 'P2', 'provider': None, 'studies': 1, 'links': qtl._links(None)},
        ]}
        with patch.object(qtl, '_catalogue', catalogue):
            self.assertEqual(qtl.available()['links'], {'Human': {'P1': {'article_url': 'https://doi.org/10.1/x'}}})
