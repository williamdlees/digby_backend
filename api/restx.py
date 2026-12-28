import traceback

from flask_jwt_extended.exceptions import NoAuthorizationError, InvalidHeaderError, WrongTokenError
from flask_restx import Api
from jwt import DecodeError, ExpiredSignatureError, InvalidSignatureError
from app import app
from sqlalchemy.orm.exc import NoResultFound
from werkzeug.utils import cached_property

# Template modelled after https://github.com/postrational/rest_api_demo by Michał Karzyński

#: Public response contract for a credential whose configured lifetime has elapsed.
EXPIRED_TOKEN_MESSAGE = 'Token has expired'

#: Public response contract for a credential that cannot be read or trusted: PyJWT echoes bytes from
#: the supplied token back in its decode errors, so ``str(e)`` is deliberately not used here and every
#: unreadable token gets the same body.
INVALID_TOKEN_MESSAGE = 'Invalid authentication token'

#: Token failures raised by flask-jwt-extended and PyJWT before any credential is accepted: a refresh
#: token presented for an access-token request (and vice versa), headers that do not parse, and
#: signatures the configured key cannot verify.
INVALID_TOKEN_EXCEPTIONS = (WrongTokenError, InvalidHeaderError, DecodeError, InvalidSignatureError)

RESPONSE_TYPES = {
    'genomic': {
        'array': ('all_samples_info', 'all_subjects_genotype', 'assemblies',
                  'data_sets', 'feature_pos', 'species'),
        'object': ('dataset_info', 'genotype', 'sequences', 'subject_info', 'subjects'),
    },
    'qtl': {
        'object': ('ascs', 'gene_summary', 'manhattan', 'pairing', 'pairing_variants',
                   'region', 'search', 'species_and_loci', 'usage_summary', 'variant',
                   'variant_lookup', 'variant_usage'),
    },
    'refbook': {
        'object': ('asc_alignment', 'asc_seqs', 'asc_tree', 'asc_usage', 'asc_zygousity',
                   'ascs_in_locus', 'ascs_overview', 'projects', 'samples',
                   'species_and_loci', 'summary', 'sunburst'),
    },
    'repseq': {
        'array': ('all_samples_info', 'all_subjects_genotype', 'ref_seqs', 'species'),
        'object': ('all_novels', 'dataset_info', 'genotype', 'novels', 'sample_info',
                   'samples', 'vdjbases_stats'),
        'file': ('download_study_genotypes', 'download_study_haplotypes',
                 'download_study_script'),
        'mixed': ('sequences',),
    },
    'reports': {'object': ('list', 'run', 'status')},
    'system': {'object': ('config', 'login', 'refresh')},
}


class DocumentedApi(Api):
    """Keep the generated operation IDs and top-level responses consistent."""

    @cached_property
    def __schema__(self):
        schema = super().__schema__
        for path, item in schema.get('paths', {}).items():
            parts = path.strip('/').split('/')
            namespace = parts[0]
            endpoint = parts[2] if namespace == 'reports' else parts[1]
            types = RESPONSE_TYPES[namespace]
            matches = [kind for kind, names in types.items() if endpoint in names]
            if len(matches) != 1:
                raise ValueError(f'Expected one response type for {path}, got {matches}')
            response_type = matches[0]
            for method in ('get', 'post', 'put', 'patch', 'delete'):
                if method not in item:
                    continue
                operation = item[method]
                operation['operationId'] = f"{namespace}_{operation['operationId']}"
                responses = operation['responses']
                if namespace == 'repseq' and endpoint == 'genotype':
                    responses.setdefault('404', {'description': 'Species or subject not found'})
                response = responses.setdefault('200', {'description': 'Success'})
                response['description'] = 'Success'
                if response_type == 'mixed':
                    response['description'] = 'An object, or an empty array for invalid input'
                    response['schema'] = {}
                elif response_type == 'array':
                    response['schema'] = {'type': 'array', 'items': {}}
                else:
                    response['schema'] = {'type': response_type}
                if response_type == 'file':
                    operation['produces'] = ['text/plain']
                if (namespace, endpoint) in (('genomic', 'subject_info'), ('repseq', 'sample_info')):
                    response['schema']['x-nullable'] = True
        return schema


api = DocumentedApi(version='1.0', title='DIgServer API', description='API for Ig Receptor gene data')


@api.errorhandler
def default_error_handler(e):
    message = 'An unhandled exception occurred.'
    app.logger.error(message)

    if not app.config['DEBUG']:
        return {'message': message}, 500


@api.errorhandler(NoAuthorizationError)
def missing_token_error_handler(e):
    return {'message': 'Authentication required'}, 401


@api.errorhandler(ExpiredSignatureError)
def expired_token_error_handler(e):
    """Ask for a refreshed credential rather than reporting an application failure."""
    return {'message': EXPIRED_TOKEN_MESSAGE}, 401


def invalid_token_error_handler(e):
    """Report an unreadable credential as invalid without echoing anything about it."""
    return {'message': INVALID_TOKEN_MESSAGE}, 422


# flask-restx consults its own error handlers before flask's generic handler, and only accepts one
# exception class per registration, so the unreadable-token family is registered explicitly.
for invalid_token_exception in INVALID_TOKEN_EXCEPTIONS:
    api.errorhandler(invalid_token_exception)(invalid_token_error_handler)


@api.errorhandler(NoResultFound)
def database_not_found_error_handler(e):
    app.logger.warning(traceback.format_exc())
    return {'message': 'A database result was required but none was found.'}, 404
