# Services related to vdjbase repseq-based data sets
from functools import wraps

import requests
from flask import jsonify, request
from flask_jwt_extended import create_access_token, set_access_cookies, jwt_required, get_jwt_identity, \
    verify_jwt_in_request, decode_token, create_refresh_token
from flask_jwt_extended.exceptions import JWTExtendedException
from flask_restx import Resource, fields
from api.restx import api, EXPIRED_TOKEN_MESSAGE, INVALID_TOKEN_MESSAGE
import json
from app import app
import time

ns = api.namespace('system', description='System-specific information')

#: Public response contract for a credential pair the configuration does not accept.
REJECTED_CREDENTIALS_MESSAGE = 'Unrecognised user name or password'


@ns.route('/config')
class ConfigApi(Resource):

    def get(self):
        """ Return internal configuration details """

        config = {
            'app_protected': not (app.config['JWT_USER'] == '' and app.config['JWT_PASSWORD'] == ''),
            'wp_news_url': app.config['WORDPRESS_NEWS_URL'],
            'wp_help_url': app.config['WORDPRESS_HELP_URL'],
            'wp_rest': app.config['WORDPRESS_REST']
        }

        # get category details from Wordpress
        #    https://renemorozowich.com/using-wordpress-rest-api-get-blogs/

        wanted_slugs = ['vdjbase_news', 'vdjbase_help']
        wp_url = {}
        wp_url['vdjbase_news'] = app.config['WORDPRESS_NEWS_URL'] + app.config['WORDPRESS_REST']
        wp_url['vdjbase_help'] = app.config['WORDPRESS_HELP_URL'] + app.config['WORDPRESS_REST']

        for wanted_slug in wanted_slugs:
            r = requests.get(wp_url[wanted_slug] + 'categories')
            if r.status_code == 200:
                resp = r.content.decode("utf-8")
                resp = json.loads(resp)

                for rec in resp:
                    if rec['slug'] == wanted_slug:
                        config[rec['slug']] = '%sposts?categories=%s' % (wp_url[wanted_slug], rec['id'])

        return config


def issue_tokens(username):
    """Build the successful login response for an accepted credential pair."""
    access_token = create_access_token(identity=app.config['JWT_USER'])
    access_token_details = decode_token(access_token)
    refresh_token = create_refresh_token(identity=app.config['JWT_USER'])
    refresh_token_details = decode_token(refresh_token)
    response = jsonify({
        "msg": "login successful",
        "username": username,
        "access_token": access_token,
        "access_token_lifetime": access_token_details['exp'] - int(time.time()),
        "refresh_token": refresh_token,
        "refresh_token_lifetime": refresh_token_details['exp'] - int(time.time()),
    })
    set_access_cookies(response, access_token)
    return response


def login_response(username, password):
    """The login contract shared by both transports: tokens when accepted, one message when not."""
    if username == app.config['JWT_USER'] and password == app.config['JWT_PASSWORD']:
        return issue_tokens(username)

    return REJECTED_CREDENTIALS_MESSAGE, 401


@ns.route("/login/<username>/<password>")
class LoginApi(Resource):
    """Legacy login transport, kept only so current clients can cut over (issue #72).

    Credentials travel in the URL path here, which web-server and proxy access logs can record;
    the JSON-body POST at /login supersedes it, and removal of this transport will be raised as
    a separate request once cutover is complete.
    """

    def get(self, username, password):
        """ Log in with credentials carried in the URL path (legacy transport, issue #72). """
        return login_response(username, password)


login_payload = ns.model('LoginPayload', {
    'username': fields.String(required=True, description='The account user name'),
    'password': fields.String(required=True, description='The account password'),
})


@ns.route('/login')
@ns.expect(login_payload)
@ns.response(400, 'A JSON body carrying username and password is required')
@ns.response(401, REJECTED_CREDENTIALS_MESSAGE)
class LoginBodyApi(Resource):
    """Login transport that keeps credentials out of the URL (issue #72)."""

    def post(self):
        """ Log in with credentials carried in the JSON request body. """
        payload = request.get_json(silent=True)
        if not isinstance(payload, dict):
            return {'message': 'A JSON body is required'}, 400

        username = payload.get('username')
        password = payload.get('password')
        if not isinstance(username, str) or not isinstance(password, str):
            return {'message': 'username and password must be strings'}, 400

        return login_response(username, password)


@ns.route("/refresh")
@ns.response(401, f"Authentication required, or '{EXPIRED_TOKEN_MESSAGE}' for an expired refresh token")
@ns.response(422, f"'{INVALID_TOKEN_MESSAGE}' for a token that cannot be read")
class RefreshApi(Resource):

    @jwt_required(refresh=True)
    def get(self):
        identity = get_jwt_identity()
        access_token = create_access_token(identity=identity)
        access_token_details = decode_token(access_token)

        response = jsonify({
            "msg": "refresh successful",
            "access_token": access_token,
            "access_token_lifetime": access_token_details['exp'] - int(time.time()),
        })

        set_access_cookies(response, access_token)
        return response


def digby_protected():

    def wrapper(fn):

        @wraps(fn)
        def decorator(*args, **kwargs):
            app_is_protected = not (app.config['JWT_USER'] == '' and app.config['JWT_PASSWORD'] == '')
            if not app_is_protected:
                # An unprotected app accepts stale tokens (e.g. cookies left over from a previous
                # password-protected deployment) by treating them as anonymous, so verification
                # is skipped entirely.
                return fn(*args, **kwargs)
            try:
                verify_jwt_in_request(optional=True)
            except JWTExtendedException:
                return "Unauthorized", 403
            # On a protected app, expired and undecodable tokens (pyjwt errors, not
            # JWTExtendedExceptions) propagate to the app-level 401/422 handlers in api.restx.
            current_identity = get_jwt_identity()
            if current_identity:
                return fn(*args, **kwargs)
            else:
                return "Unauthorized", 403

        return decorator

    return wrapper
