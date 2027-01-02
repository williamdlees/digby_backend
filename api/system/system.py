# Services related to vdjbase repseq-based data sets
from functools import wraps

import requests
from flask import jsonify
from flask_jwt_extended import create_access_token, set_access_cookies, jwt_required, get_jwt_identity, \
    verify_jwt_in_request, decode_token, create_refresh_token
from flask_jwt_extended.exceptions import JWTExtendedException
from flask_restx import Resource
from api.restx import api, EXPIRED_TOKEN_MESSAGE, INVALID_TOKEN_MESSAGE
import json
from app import app
import time

ns = api.namespace('system', description='System-specific information')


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


@ns.route("/login/<username>/<password>")
class LoginApi(Resource):

    def get(self, username, password):
        if username == app.config['JWT_USER'] and password == app.config['JWT_PASSWORD']:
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

        return "Unrecognised user name or password", 401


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
