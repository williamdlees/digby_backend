import atexit
from contextlib import ExitStack
import importlib
import os
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch

from flask.config import Config
import requests


ROOT = Path(__file__).resolve().parents[1]
_backend = None
_mode = None
_temporary_files = tempfile.TemporaryDirectory(prefix='digby-test-output-')
atexit.register(_temporary_files.cleanup)
_unit_patches = ExitStack()
atexit.register(_unit_patches.close)


class IntegrationPrerequisiteError(RuntimeError):
    pass


def integration_static_path():
    return Path(os.environ.get('DIGBY_TEST_STATIC_PATH', ROOT / 'static')).resolve()


def check_integration_files():
    static = integration_static_path()
    required = [
        static / 'study_data' / 'VDJbase' / 'db' / 'Human' / 'IGH' / 'db.sqlite3',
        static / 'study_data' / 'Genomic' / 'db',
        static / 'study_data' / 'VDJbase' / 'samples' / 'Human' / 'IGH',
    ]
    missing = [str(path) for path in required if not path.exists()]
    if missing:
        raise IntegrationPrerequisiteError('Missing integration prerequisites: ' + ', '.join(missing))


def load_app(integration=False):
    global _backend, _mode
    if _backend is not None:
        if integration != _mode:
            raise RuntimeError('Unit and integration initialization require separate processes')
        return _backend
    if 'app' in sys.modules:
        raise RuntimeError('Load the test application before importing app')
    if integration:
        check_integration_files()

    original_from_pyfile = Config.from_pyfile
    output = Path(_temporary_files.name)

    def test_configuration(config, filename, silent=False):
        if filename not in ('config.cfg', 'secret.cfg'):
            return original_from_pyfile(config, filename, silent)
        loaded = original_from_pyfile(config, str(ROOT / 'tests' / 'test_config.cfg'))
        config.update(
            STATIC_PATH=str(integration_static_path() if integration else output),
            OUTPUT_PATH=str(output), UPLOAD_PATH=str(output), EXPORT_DIR=str(output),
        )
        if integration:
            config['MADC_URL'] = os.environ.get('DIGBY_TEST_MADC_URL', config['MADC_URL'])
        return loaded

    with ExitStack() as startup:
        startup.enter_context(patch.object(Config, 'from_pyfile', test_configuration))
        startup.enter_context(patch('custom_logging.init_logging'))
        if integration:
            original_request = requests.sessions.Session.request

            def bounded_request(session, method, url, **kwargs):
                kwargs.setdefault('timeout', 30)
                return original_request(session, method, url, **kwargs)

            startup.enter_context(patch.object(requests.sessions.Session, 'request', bounded_request))
        else:
            startup.enter_context(patch('db.vdjbase_db.study_data_db_init', return_value={}))
            startup.enter_context(patch('db.madc.madc_init', return_value={}))
        backend = importlib.import_module('app')

    if integration:
        provider = backend.vdjbase_dbs.get('Human', {}).get('IGH')
        if provider is None:
            raise IntegrationPrerequisiteError('Integration tests require a loaded Human IGH database')
        if not backend.madc_index.get(provider.taxid, {}).get('IGH'):
            raise IntegrationPrerequisiteError('Integration tests require an available Human IGH MADC index')
    else:
        _unit_patches.enter_context(patch.object(
            requests.sessions.Session, 'request',
            side_effect=RuntimeError('Unit tests must mock outbound HTTP requests'),
        ))
    _backend, _mode = backend, integration
    return backend
