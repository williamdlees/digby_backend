"""Authentication and refresh contracts exercised through real Flask requests (issue #29).

`RefreshAuthenticationTests` below keeps the cases already recorded in the frozen Python 3.9
reference; the classes after it pin the wider surface ticket #29 asks to verify on that same
runtime, using small synthetic credentials rather than any deployed secret.

No case stubs request handling or authentication logic. Each issues a real request through the
test client and asserts the status code and public response fields the application returns, so
these are contract evidence rather than assertions about internals. Tokens are created under the
patched configuration inside an application context because flask-jwt-extended reads signing keys
and lifetimes from the current application. Cases for a missing token stay in
`RefreshAuthenticationTests`, which already covers that path, so they are not repeated here.

`InvalidRefreshTokenContractTests` is pinned at *reference* behavior instead of approved
contracts and says so: it records what the frozen runtime answers, so changing it later shows up
as a deliberate contract change rather than a test silently updated to match. Issue #71 covers
those invalid-token responses, which should be 401/422 rather than a generic failure.
"""

import datetime
import unittest
from unittest.mock import patch

from flask_jwt_extended import create_access_token, create_refresh_token, decode_token

from tests.support import load_app

backend = load_app()

LOGIN_URL = '/api/system/login'
REFRESH_URL = '/api/system/refresh'
TEST_USER = 'ref-user'
TEST_PASSWORD = 'ref-pass'
REJECTED_CREDENTIALS_MESSAGE = 'Unrecognised user name or password'
AUTH_REQUIRED_BODY = {'message': 'Authentication required'}
GENERIC_FAILURE_MESSAGE = 'An unhandled exception occurred.'
GENERIC_FAILURE_BODY = {'message': GENERIC_FAILURE_MESSAGE}
TOKEN_CREATORS = {'access': create_access_token, 'refresh': create_refresh_token}


def bearer(token):
    return {'Authorization': f'Bearer {token}'}


class AuthenticatedApiTestCase(unittest.TestCase):
    """Non-debug requests against credentials configured for this suite."""

    def setUp(self):
        config = patch.dict(
            backend.app.config, TESTING=False, DEBUG=False, PROPAGATE_EXCEPTIONS=False,
            JWT_SECRET_KEY='test-secret-key', JWT_USER=TEST_USER, JWT_PASSWORD=TEST_PASSWORD,
        )
        config.start()
        self.addCleanup(config.stop)
        self.client = backend.app.test_client()

    def create_token(self, token_type, identity=TEST_USER, expires_delta=None):
        with backend.app.app_context():
            return TOKEN_CREATORS[token_type](identity=identity, expires_delta=expires_delta)

    def expired_token(self, token_type, identity=TEST_USER):
        """A token whose expiry is already in the past."""
        delta = datetime.timedelta(seconds=-5)
        return self.create_token(token_type, identity=identity, expires_delta=delta)

    def decoded_claims(self, token):
        """Read a token under the current configuration.

        ``window`` is the expiry offset from issue-at time: it must equal the configured lifetime
        for that token type, which makes the claim-level contract checkable without depending on
        wall-clock ordering between creation and use.
        """
        with backend.app.app_context():
            claims = decode_token(token)
        return {'sub': claims['sub'], 'type': claims['type'], 'fresh': claims['fresh'],
                'window': claims['exp'] - claims['iat']}

    def assert_declared_lifetime(self, reported, window_seconds):
        """Assert a lifetime the endpoint reports stays inside the token's configured window.

        The endpoints report remaining lifetime as ``exp - now`` rather than as the token's own
        issued-at/expiry pair, so only the configured window can bound the value.
        """
        self.assertGreaterEqual(reported, 1)
        self.assertLessEqual(reported, window_seconds)

    def assert_access_token_contract(self, body, identity=TEST_USER):
        """Assert the token in ``body`` and its declared lifetime match the app configuration."""
        claims = self.decoded_claims(body['access_token'])
        window_seconds = int(backend.app.config['JWT_ACCESS_TOKEN_EXPIRES'].total_seconds())

        self.assertEqual(claims['type'], 'access')
        self.assertFalse(claims['fresh'])
        self.assertEqual(claims['sub'], identity)
        self.assertEqual(claims['window'], window_seconds)
        self.assert_declared_lifetime(body['access_token_lifetime'], window_seconds)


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


class LoginContractTests(AuthenticatedApiTestCase):
    """Accepted and rejected credentials on the login endpoint."""

    def login_url(self, username=TEST_USER, password=TEST_PASSWORD):
        return f'{LOGIN_URL}/{username}/{password}'

    def test_accepted_credentials_return_the_exact_public_fields(self):
        response = self.client.get(self.login_url())
        body = response.get_json(silent=True)

        self.assertEqual(response.status_code, 200)
        self.assertIsNotNone(body, 'a successful login must answer JSON')
        self.assertEqual(set(body), {'msg', 'username', 'access_token', 'access_token_lifetime',
                                     'refresh_token', 'refresh_token_lifetime'})
        self.assertEqual(body['msg'], 'login successful')
        self.assertEqual(body['username'], TEST_USER)

        refresh_claims = self.decoded_claims(body['refresh_token'])
        self.assertEqual(refresh_claims['type'], 'refresh')
        self.assertEqual(refresh_claims['sub'], TEST_USER)
        self.assert_declared_lifetime(
            body['refresh_token_lifetime'],
            int(backend.app.config['JWT_REFRESH_TOKEN_EXPIRES'].total_seconds()),
        )
        self.assert_access_token_contract(body)

    def test_successful_login_sets_an_access_cookie_and_no_refresh_cookie(self):
        response = self.client.get(self.login_url())
        cookies = response.headers.get('Set-Cookie', '')

        self.assertEqual(response.status_code, 200)
        # The refresh token is returned in the body only; the access cookie is what the browser
        # carries on later requests.
        self.assertIn('access_token_cookie', cookies)
        self.assertNotIn('refresh_token_cookie', cookies)

    def test_rejected_password_returns_401_with_the_public_message(self):
        response = self.client.get(self.login_url(password='wrong-password'))

        self.assertEqual(response.status_code, 401)
        self.assertEqual(response.headers['Content-Type'], 'application/json')
        self.assertEqual(response.get_json(silent=True), REJECTED_CREDENTIALS_MESSAGE)

    def test_unknown_username_is_indistinguishable_from_a_wrong_password(self):
        wrong_password = self.client.get(self.login_url(password='wrong-password'))
        unknown_user = self.client.get(self.login_url(username='no-such-user', password=TEST_PASSWORD))

        self.assertEqual(wrong_password.status_code, unknown_user.status_code)
        self.assertEqual(wrong_password.get_json(silent=True), unknown_user.get_json(silent=True))
        self.assertEqual(unknown_user.status_code, 401)

    def test_credential_comparison_is_case_sensitive(self):
        for username, password in ((TEST_USER.upper(), TEST_PASSWORD), (TEST_USER, TEST_PASSWORD.upper())):
            with self.subTest(username=username, password=password):
                response = self.client.get(self.login_url(username=username, password=password))
                self.assertEqual(response.status_code, 401)
                self.assertEqual(response.get_json(silent=True), REJECTED_CREDENTIALS_MESSAGE)

    def test_tokens_from_a_successful_login_can_authorize_a_refresh(self):
        body = self.client.get(self.login_url()).get_json()

        response = self.client.get(REFRESH_URL, headers=bearer(body['refresh_token']))

        self.assertEqual(response.status_code, 200)
        self.assert_access_token_contract(response.get_json())


class RefreshContractTests(AuthenticatedApiTestCase):
    """Exact public contract for an accepted refresh token on the refresh endpoint."""

    def test_valid_refresh_token_returns_the_exact_public_fields(self):
        response = self.client.get(REFRESH_URL, headers=bearer(self.create_token('refresh')))
        body = response.get_json(silent=True)

        self.assertEqual(response.status_code, 200)
        self.assertIsNotNone(body, 'a successful refresh must answer JSON')
        self.assertEqual(set(body), {'msg', 'access_token', 'access_token_lifetime'})
        self.assertEqual(body['msg'], 'refresh successful')
        self.assertIn('access_token_cookie', response.headers.get('Set-Cookie', ''))
        self.assert_access_token_contract(body)

    def test_refreshed_access_token_still_carries_the_callers_identity(self):
        body = self.client.get(REFRESH_URL, headers=bearer(self.create_token('refresh'))).get_json()

        # A refreshed token is a new access token for the same principal, not an impersonation of
        # whoever presented it.
        self.assertEqual(self.decoded_claims(body['access_token'])['sub'], TEST_USER)


class InvalidRefreshTokenContractTests(AuthenticatedApiTestCase):
    """Reference behavior for tokens that must not authorize a refresh (issue #29).

    Every case below asserts what the frozen Python 3.9 reference answers rather than an approved
    contract, except `test_other_authorization_schemes_are_treated_as_no_credentials`: flask-restx's
    generic error handler catches token failures before flask-jwt-extended's JSON callbacks can run,
    so malformed, expired and wrong-purpose tokens answer HTTP 500 with a generic message instead of
    the library's 401/422. Pinning them here keeps the baseline honest; changing that is a public
    response change recorded in issue #71.
    """

    def setUp(self):
        super().setUp()
        # These requests answer through flask-restx's generic handler, which logs what it could
        # not classify. Capturing the logger keeps the failure record assertable and stops a real
        # application traceback from interrupting test output.
        logged = patch.object(backend.app.logger, 'error')
        self.application_error_log = logged.start()
        self.addCleanup(logged.stop)

    def assert_generic_failure(self, response):
        self.assertEqual(response.status_code, 500)
        self.assertEqual(response.get_json(), GENERIC_FAILURE_BODY)
        messages = [call.args[0] for call in self.application_error_log.mock_calls if call.args]
        self.assertIn(GENERIC_FAILURE_MESSAGE, messages)

    def test_access_token_used_for_a_refresh_is_rejected(self):
        response = self.client.get(REFRESH_URL, headers=bearer(self.create_token('access')))

        self.assert_generic_failure(response)

    def test_access_token_issued_by_a_refresh_is_still_wrong_purpose(self):
        refreshed = self.client.get(REFRESH_URL, headers=bearer(self.create_token('refresh')))

        response = self.client.get(REFRESH_URL, headers=bearer(refreshed.get_json()['access_token']))

        # Chained tokens keep the same type, so refreshing a refreshed access token fails the
        # same way as presenting any other access token.
        self.assert_generic_failure(response)

    def test_expired_refresh_token_is_rejected(self):
        response = self.client.get(REFRESH_URL, headers=bearer(self.expired_token('refresh')))

        self.assert_generic_failure(response)

    def test_malformed_authorization_value_is_rejected(self):
        response = self.client.get(REFRESH_URL, headers={'Authorization': 'Bearer not.a.jwt'})

        self.assert_generic_failure(response)

    def test_token_signed_with_a_different_secret_is_rejected(self):
        with patch.dict(backend.app.config, JWT_SECRET_KEY='a-different-secret'):
            other_secret_token = self.create_token('refresh', identity='someone-else')

        response = self.client.get(REFRESH_URL, headers=bearer(other_secret_token))

        self.assert_generic_failure(response)

    def test_other_authorization_schemes_are_treated_as_no_credentials(self):
        # A non-`Bearer` value never reaches token parsing, so this stays at the application's
        # intended 401 rather than the reference 500 (see `missing_token_error_handler`).
        for authorization in ('Token abc', 'abc'):
            with self.subTest(authorization=authorization):
                response = self.client.get(REFRESH_URL, headers={'Authorization': authorization})

                self.assertEqual(response.status_code, 401)
                self.assertEqual(response.get_json(), AUTH_REQUIRED_BODY)


if __name__ == '__main__':
    unittest.main()
