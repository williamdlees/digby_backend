import unittest
from unittest.mock import patch

from flask_jwt_extended import create_refresh_token


with patch('custom_logging.init_logging'), \
        patch('db.vdjbase_db.study_data_db_init', return_value={}), \
        patch('db.madc.madc_init', return_value={}):
    import app as backend


class RefreshAuthenticationTests(unittest.TestCase):
    def setUp(self):
        config = patch.dict(
            backend.app.config, TESTING=False, DEBUG=False,
            PROPAGATE_EXCEPTIONS=False, JWT_SECRET_KEY='test-secret-key',
        )
        config.start()
        self.addCleanup(config.stop)
        self.client = backend.app.test_client()

    def test_missing_refresh_token_returns_unauthorized_without_exception_log(self):
        with patch.object(backend.app, 'log_exception') as log_exception, \
                patch.object(backend.app.logger, 'error') as log_error:
            response = self.client.get('/api/system/refresh')

        self.assertEqual(response.status_code, 401)
        self.assertEqual(response.get_json(), {'message': 'Authentication required'})
        log_exception.assert_not_called()
        log_error.assert_not_called()

    def test_valid_refresh_token_returns_access_token(self):
        with backend.app.app_context():
            token = create_refresh_token(identity='test-user')

        response = self.client.get(
            '/api/system/refresh', headers={'Authorization': f'Bearer {token}'},
        )

        self.assertEqual(response.status_code, 200)
        self.assertIn('access_token', response.get_json())


if __name__ == '__main__':
    unittest.main()
