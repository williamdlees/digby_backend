#!/usr/bin/env python
"""Executable check for application and background-processing initialization.

This is the self-contained operation check required by issue #45 of [the migration plan](docs/python-3.14-migration.md).
It verifies, in order:

1. the application boots through the same harness configuration the unit suite uses, so "initialization" means what
   production import-time initialization does rather than a mocked stand-in;
2. the background task ``extensions.run_report`` is registered on the celery singleton and carries the ContextTask
   patch semantics that give tasks Flask application context outside request handling;
3. the worker machinery starts for real against an in-process kombu memory transport: a WorkController worker is
   started, one probe task is published through it, and the probe's execution is observed through a filesystem
   artifact before the worker is stopped cleanly;
4. what still requires real services is recorded as unverified rather than silently assumed working (see below).

No RabbitMQ or Redis service is contacted: the broker transport is overridden to ``memory://`` and the result backend
to an in-memory cache for the duration of this check only. Delivery over the configured pyamqp/redis endpoints, and
full report execution through the deployed queue, remain unverified until genuine integration runs; they are tracked
by issue #48.

Run from a checkout root with either supported interpreter (Python 3.9 frozen reference or Python 3.14 runtime):

    python check_background_processing.py

Exit status is 0 when every check passes and non-zero otherwise.
"""

import sys
import tempfile
import threading
import time
from pathlib import Path
from celery.worker.worker import WorkController

#: Longest wait for the worker to consume the probe task, then to shut down after being stopped.
WORKER_CONSUME_TIMEOUT_SECONDS = 20.0
WORKER_STOP_TIMEOUT_SECONDS = 10.0

#: The registered report task must keep this name; api/reports/reports.py dispatches through it.
REPORT_TASK_NAME = 'extensions.run_report'


def check_worker_construction(app):
    """Return a WorkController bound to the application's celery singleton."""
    controller = WorkController(app)
    if controller.app is not app:
        raise RuntimeError('WorkController is not bound to the application celery instance')
    return controller


def run_checks():
    from tests.support import load_app

    # 1. boots through the same harness configuration the unit suite uses
    backend = load_app()
    flask_app, extensions_module = backend.app, sys.modules['extensions']
    celery_singleton = extensions_module.celery

    print('Flask application booted through the unit harness: {}'.format(flask_app.name))

    # 2. registration and ContextTask patch semantics
    if REPORT_TASK_NAME not in celery_singleton.tasks:
        raise RuntimeError(
            'registered report task {} is missing from the celery registry'.format(REPORT_TASK_NAME))
    registered_task = celery_singleton.tasks[REPORT_TASK_NAME]
    task_mro_names = [layer.__name__ for layer in registered_task.__class__.__mro__]
    if 'ContextTask' not in task_mro_names:
        raise RuntimeError('report task does not carry ContextTask patch semantics')

    @extensions_module.celery.task(name='check.probe_direct')
    def probe_direct():
        import flask
        return {'has_app_context': flask.has_app_context(), 'app_present': flask.current_app is not None}

    try:
        result = probe_direct()
    except Exception as error:
        raise RuntimeError('direct task invocation failed outside an app context: {!r}'.format(error))
    if not (result.get('has_app_context') and result.get('app_present')):
        raise RuntimeError(
            'task invoked outside Flask context without ContextTask fallback: {}'.format(result))
    print('background task registered with ContextTask semantics; direct invocation gains app context')

    # 3. a real worker against the in-process memory transport
    celery_singleton.conf['broker_url'] = 'memory://'
    celery_singleton.conf['broker_transport_options'] = {}
    celery_singleton.conf['result_backend'] = 'cache+memory:///'

    @extensions_module.celery.task(name='check.probe_worker')
    def probe_worker(path):
        Path(path).write_text('consumed')

    controller = check_worker_construction(celery_singleton)
    target_directory = tempfile.TemporaryDirectory(prefix='digby-check-worker-')
    artifact = Path(target_directory.name) / 'probe.txt'

    worker_thread = threading.Thread(target=controller.start, daemon=True)
    worker_thread.start()
    try:
        deadline = time.monotonic() + WORKER_CONSUME_TIMEOUT_SECONDS
        # every send_task call below happens on this thread, so the collected publish errors
        # need no cross-thread synchronization; they are re-published each poll because the
        # worker only picks a task up after it has fully started
        publishing_errors = []
        while not artifact.exists():
            if time.monotonic() > deadline:
                raise RuntimeError(
                    'worker did not consume the probe task within {}s; memory transport delivery failed'.format(
                        WORKER_CONSUME_TIMEOUT_SECONDS))
            try:
                celery_singleton.send_task('check.probe_worker', args=[str(artifact)])
            except Exception as error:
                publishing_errors.append(repr(error))
            time.sleep(0.25)
        if artifact.read_text() != 'consumed':
            raise RuntimeError('worker produced unexpected probe artifact: {!r}'.format(artifact.read_text()))
        if publishing_errors:
            raise RuntimeError('errors while publishing the probe task: {}'.format(publishing_errors))
    finally:
        controller.stop()
        worker_thread.join(WORKER_STOP_TIMEOUT_SECONDS)
        if worker_thread.is_alive():
            raise RuntimeError(
                'worker did not stop within {}s; WorkController shutdown is broken'.format(
                    WORKER_STOP_TIMEOUT_SECONDS))

    print('solo-pool worker consumed a published probe task over the memory transport and stopped cleanly')

    # 4. what remains unverified until genuine integration execution
    print(
        'UNVERIFIED (service-backed, tracked by issue #48): brokered delivery to the configured pyamqp endpoint,'
        '\n           result retrieval from the redis backend, and report execution through the deployed queue.\n'
        '           Mocked startup does not establish worker or service correctness.')

    print('\nAll initialization checks passed')
    return 0


def main():
    try:
        return run_checks()
    except Exception as error:
        print('\nFAILED: {}'.format(error))
        return 1


if __name__ == '__main__':
    sys.exit(main())
