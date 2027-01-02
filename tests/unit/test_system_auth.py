"""Authentication and refresh contracts exercised through real Flask requests (issue #29).

The tests pin the current login and refresh contracts using small synthetic credentials rather
than any deployed secret. Some cases originated in the historical Python 3.9 reference.

No case stubs request handling or authentication logic. Each issues a real request through the
test client and asserts the status code and public response fields the application returns, so
these are contract evidence rather than assertions about internals. Tokens are created under the
patched configuration inside an application context because flask-jwt-extended reads signing keys
and lifetimes from the current application. Cases for a missing token stay in
`RefreshAuthenticationTests`, which already covers that path, so they are not repeated here.

`InvalidRefreshTokenContractTests` records the approved contract for tokens that cannot authorize
a refresh (issue #71). It replaced the pinned *reference* behavior of issue #29, where those
requests answered HTTP 500 with a generic message; each case below is now an explicit response
contract rather than a description of what the older runtime happened to emit.

Login is exercised over both supported credential transports (issue #72): the legacy URL-path GET
kept so current clients can cut over, and the JSON-body POST that supersedes it. The two share one
approved contract through `LoginContractMixin`. `LoginCredentialLoggingTests` pins that
credentials never reach application log output on either transport.
"""

import datetime
import logging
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
EXPIRED_TOKEN_MESSAGE = 'Token has expired'
INVALID_TOKEN_MESSAGE = 'Invalid authentication token'
GENERIC_FAILURE_MESSAGE = 'An unhandled exception occurred.'
TOKEN_CREATORS = {'access': create_access_token, 'refresh': create_refresh_token}


def bearer(token):
    return {'Authorization': f'Bearer {token}'}


def capture_application_log_records(test_case):
    """Collect records logged through the application logger for the duration of a test."""
    records = []

    class _Capture(logging.Handler):
        def emit(self, record):
            records.append(record)

    handler = _Capture()
    backend.app.logger.addHandler(handler)
    test_case.addCleanup(backend.app.logger.removeHandler, handler)
    return records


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


class LoginContractMixin:
    """The login response contract shared by every supported credential transport (issue #72).

    Each transport implements ``login`` and is held to the same approved public behaviour: the
    exact success fields, the access cookie, and one indistinguishable rejection message.
    """

    def login(self, username=TEST_USER, password=TEST_PASSWORD):
        raise NotImplementedError

    def test_accepted_credentials_return_the_exact_public_fields(self):
        response = self.login()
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
        response = self.login()
        cookies = response.headers.get('Set-Cookie', '')

        self.assertEqual(response.status_code, 200)
        # The refresh token is returned in the body only; the access cookie is what the browser
        # carries on later requests.
        self.assertIn('access_token_cookie', cookies)
        self.assertNotIn('refresh_token_cookie', cookies)

    def test_rejected_password_returns_401_with_the_public_message(self):
        response = self.login(password='wrong-password')

        self.assertEqual(response.status_code, 401)
        self.assertEqual(response.headers['Content-Type'], 'application/json')
        self.assertEqual(response.get_json(silent=True), REJECTED_CREDENTIALS_MESSAGE)

    def test_unknown_username_is_indistinguishable_from_a_wrong_password(self):
        wrong_password = self.login(password='wrong-password')
        unknown_user = self.login(username='no-such-user', password=TEST_PASSWORD)

        self.assertEqual(wrong_password.status_code, unknown_user.status_code)
        self.assertEqual(wrong_password.get_json(silent=True), unknown_user.get_json(silent=True))
        self.assertEqual(unknown_user.status_code, 401)

    def test_credential_comparison_is_case_sensitive(self):
        for username, password in ((TEST_USER.upper(), TEST_PASSWORD), (TEST_USER, TEST_PASSWORD.upper())):
            with self.subTest(username=username, password=password):
                response = self.login(username=username, password=password)
                self.assertEqual(response.status_code, 401)
                self.assertEqual(response.get_json(silent=True), REJECTED_CREDENTIALS_MESSAGE)

    def test_tokens_from_a_successful_login_can_authorize_a_refresh(self):
        body = self.login().get_json()

        response = self.client.get(REFRESH_URL, headers=bearer(body['refresh_token']))

        self.assertEqual(response.status_code, 200)
        self.assert_access_token_contract(response.get_json())


class UrlPathLoginContractTests(LoginContractMixin, AuthenticatedApiTestCase):
    """The legacy URL-path transport, kept only so current clients can cut over (issue #72).

    Credentials travel in the URL here; the JSON-body POST endpoint supersedes it, and removal of
    this transport will be raised as a separate request once cutover is complete.
    """

    def login(self, username=TEST_USER, password=TEST_PASSWORD):
        return self.client.get(f'{LOGIN_URL}/{username}/{password}')


class JsonBodyLoginContractTests(LoginContractMixin, AuthenticatedApiTestCase):
    """The body-based transport: POST with the credentials in a JSON request body (issue #72)."""

    def login(self, username=TEST_USER, password=TEST_PASSWORD):
        return self.client.post(LOGIN_URL, json={'username': username, 'password': password})

    def test_request_without_a_json_body_is_rejected(self):
        response = self.client.post(LOGIN_URL)

        self.assertEqual(response.status_code, 400)
        self.assertEqual(response.get_json(silent=True), {'message': 'A JSON body is required'})

    def test_request_with_a_non_json_body_is_rejected(self):
        response = self.client.post(LOGIN_URL, data=f'username={TEST_USER}&password={TEST_PASSWORD}')

        self.assertEqual(response.status_code, 400)
        self.assertEqual(response.get_json(silent=True), {'message': 'A JSON body is required'})

    def test_request_missing_a_credential_field_is_rejected(self):
        for payload in ({'username': TEST_USER}, {'password': TEST_PASSWORD}, {}):
            with self.subTest(payload=payload):
                response = self.client.post(LOGIN_URL, json=payload)

                self.assertEqual(response.status_code, 400)
                self.assertEqual(response.get_json(silent=True),
                                 {'message': 'username and password must be strings'})


class LoginCredentialLoggingTests(AuthenticatedApiTestCase):
    """Credentials must not reach application log output on either login transport (issue #72).

    The body-based POST never carries credentials in the URL, and the legacy URL-path transport
    is redacted by the request formatter, so no application log record can contain a password.
    Proxy and web-server access logs sit outside the application; the redaction they need while
    the legacy transport exists is documented in docs/login-credentials.md.
    """

    def test_legacy_login_credentials_are_redacted_by_the_request_formatter(self):
        from custom_logging import RequestFormatter

        formatter = RequestFormatter('%(url)s')
        record = logging.LogRecord('test', logging.INFO, __file__, 1, 'message', None, None)
        with backend.app.test_request_context(f'{LOGIN_URL}/{TEST_USER}/{TEST_PASSWORD}'):
            formatted = formatter.format(record)

        self.assertNotIn(TEST_USER, formatted)
        self.assertNotIn(TEST_PASSWORD, formatted)
        self.assertIn('***/***', formatted)

    def test_redaction_leaves_other_urls_untouched(self):
        from custom_logging import redact_login_credentials

        for url in ('https://example.org/api/system/config',
                    'https://example.org/api/system/refresh',
                    f'https://example.org{LOGIN_URL}'):
            with self.subTest(url=url):
                self.assertEqual(redact_login_credentials(url), url)

    def test_successful_body_login_emits_no_credentials_in_application_logs(self):
        records = capture_application_log_records(self)

        response = self.client.post(LOGIN_URL, json={'username': TEST_USER, 'password': TEST_PASSWORD})

        self.assertEqual(response.status_code, 200)
        for record in records:
            self.assertNotIn(TEST_PASSWORD, record.getMessage())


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
    """Approved responses for tokens that must not authorize a refresh (issue #71).

    The frozen Python 3.9 reference answered every one of these with HTTP 500 and the generic
    message, because flask-restx's generic error handler ran first and there were no token-specific
    handlers registered above it. Token failures now answer client-appropriate statuses: expired
    tokens ask for a refreshed credential, while malformed, wrong-purpose and foreign-signature
    tokens are reported as invalid authentication. None of them may echo anything about the
    supplied token back to the client.

    `test_other_authorization_schemes_are_treated_as_no_credentials` is unchanged by that: a value
    that is not a `Bearer` credential never reaches token parsing, so it stays at the application's
    existing 401 contract.
    """

    def setUp(self):
        super().setUp()
        # Rejected tokens must not be recorded as application failures. Capturing the logger keeps
        # that assertion explicit and stops a real traceback from interrupting test output if one
        # ever escapes to flask's generic handler.
        logged = patch.object(backend.app.logger, 'error')
        self.application_error_log = logged.start()
        self.addCleanup(logged.stop)

    def assert_token_rejected(self, response, status, message):
        """Assert a token was refused with the declared public response."""
        self.assertEqual(response.status_code, status)
        self.assertEqual(response.get_json(), {'message': message})
        messages = [call.args[0] for call in self.application_error_log.mock_calls if call.args]
        self.assertNotIn(GENERIC_FAILURE_MESSAGE, messages)

    def test_access_token_used_for_a_refresh_is_invalid(self):
        response = self.client.get(REFRESH_URL, headers=bearer(self.create_token('access')))

        self.assert_token_rejected(response, 422, INVALID_TOKEN_MESSAGE)

    def test_access_token_issued_by_a_refresh_is_still_wrong_purpose(self):
        refreshed = self.client.get(REFRESH_URL, headers=bearer(self.create_token('refresh')))

        response = self.client.get(REFRESH_URL, headers=bearer(refreshed.get_json()['access_token']))

        # Chained tokens keep the same type, so refreshing a refreshed access token fails the
        # same way as presenting any other access token.
        self.assert_token_rejected(response, 422, INVALID_TOKEN_MESSAGE)

    def test_expired_refresh_token_is_rejected(self):
        response = self.client.get(REFRESH_URL, headers=bearer(self.expired_token('refresh')))

        self.assert_token_rejected(response, 401, EXPIRED_TOKEN_MESSAGE)

    def test_malformed_authorization_value_is_invalid(self):
        response = self.client.get(REFRESH_URL, headers={'Authorization': 'Bearer not.a.jwt'})

        self.assert_token_rejected(response, 422, INVALID_TOKEN_MESSAGE)

    def test_token_signed_with_a_different_secret_is_invalid(self):
        with patch.dict(backend.app.config, JWT_SECRET_KEY='a-different-secret'):
            other_secret_token = self.create_token('refresh', identity='someone-else')

        response = self.client.get(REFRESH_URL, headers=bearer(other_secret_token))

        self.assert_token_rejected(response, 422, INVALID_TOKEN_MESSAGE)

    def test_other_authorization_schemes_are_treated_as_no_credentials(self):
        # A non-`Bearer` value never reaches token parsing, so this stays at the application's
        # intended 401 rather than the reference 500 (see `missing_token_error_handler`).
        for authorization in ('Token abc', 'abc'):
            with self.subTest(authorization=authorization):
                response = self.client.get(REFRESH_URL, headers={'Authorization': authorization})

                self.assertEqual(response.status_code, 401)
                self.assertEqual(response.get_json(), AUTH_REQUIRED_BODY)


class UnprotectedStaleTokenTests(unittest.TestCase):
    """`digby_protected` must ignore stale or invalid tokens when the app is unprotected.

    Switching an app from protected to unprotected leaves the previous access cookie in the
    browser. That token is now expired or signed under a removed secret, but the app requires
    no authentication at all, so the guard must treat the stale token as absence and serve the
    request. Protected apps keep rejecting such tokens.
    """

    SPECIES_URL = '/api/repseq/species'

    def setUp(self):
        config = patch.dict(
            backend.app.config, TESTING=True, DEBUG=False, PROPAGATE_EXCEPTIONS=False,
            JWT_SECRET_KEY='test-secret-key',
        )
        config.start()
        self.addCleanup(config.stop)
        self.client = backend.app.test_client()

    def create_token(self):
        """An expired access token, created under this suite's signing key."""
        with backend.app.app_context():
            return create_access_token(identity='stale-user',
                                       expires_delta=datetime.timedelta(seconds=-5))

    def create_token_under_other_secret(self):
        """An access token signed with a secret the deployment no longer uses."""
        with patch.dict(backend.app.config, JWT_SECRET_KEY='a-secret-this-deployment-no-longer-uses-32'):
            with backend.app.app_context():
                return create_access_token(identity='stale-user')

    def get_species(self):
        """Request the simplest guarded endpoint, with its databases stubbed empty."""
        from api.vdjbase import vdjbase
        with patch.object(vdjbase, 'vdjbase_dbs', {}), patch.object(vdjbase, 'genomic_dbs', {}):
            return self.client.get(self.SPECIES_URL)

    def with_unprotected_app(self):
        credentials = patch.dict(backend.app.config, JWT_USER='', JWT_PASSWORD='')
        credentials.start()
        self.addCleanup(credentials.stop)

    def with_protected_app(self):
        credentials = patch.dict(backend.app.config, JWT_USER=TEST_USER, JWT_PASSWORD=TEST_PASSWORD)
        credentials.start()
        self.addCleanup(credentials.stop)

    def test_expired_cookie_is_ignored_when_unprotected(self):
        self.with_unprotected_app()
        self.client.set_cookie('access_token_cookie', self.create_token())
        response = self.get_species()

        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.get_json(), [])

    def test_token_from_a_removed_secret_is_ignored_when_unprotected(self):
        self.with_unprotected_app()
        self.client.set_cookie('access_token_cookie', self.create_token_under_other_secret())
        response = self.get_species()

        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.get_json(), [])

    def test_valid_token_still_authorizes_when_unprotected(self):
        self.with_unprotected_app()
        with backend.app.app_context():
            token = create_access_token(identity=TEST_USER)
        response = self.client.get(self.SPECIES_URL, headers=bearer(token))

        self.assertEqual(response.status_code, 200)

    def test_expired_token_is_still_rejected_when_protected(self):
        # The guard only catches JWTExtendedException, so the pyjwt expiry error escapes to the
        # app-level handler in api.restx: the public contract is 401 "Token has expired".
        self.with_protected_app()
        response = self.client.get(
            self.SPECIES_URL, headers=bearer(self.create_token()))

        self.assertEqual(response.status_code, 401)

    def test_missing_token_is_still_rejected_when_protected(self):
        self.with_protected_app()
        response = self.get_species()

        self.assertEqual(response.status_code, 403)


class RefreshResponseDocumentationTests(unittest.TestCase):
    """The refresh endpoint declares its rejection responses in the generated OpenAPI spec."""

    def test_rejection_responses_are_declared_for_the_refresh_endpoint(self):
        from api.restx import EXPIRED_TOKEN_MESSAGE, INVALID_TOKEN_MESSAGE

        response = backend.app.test_client().get('/api/swagger.json')
        self.assertEqual(response.status_code, 200)
        responses = response.get_json()['paths']['/system/refresh']['get']['responses']

        self.assertEqual(sorted(responses), ['200', '401', '422'])
        self.assertIn(EXPIRED_TOKEN_MESSAGE, responses['401']['description'])
        self.assertIn(INVALID_TOKEN_MESSAGE, responses['422']['description'])


if __name__ == '__main__':
    unittest.main()
