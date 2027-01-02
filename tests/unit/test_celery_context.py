import unittest

import flask

from tests.support import load_app


backend = load_app()


class CeleryContextTests(unittest.TestCase):
    def test_task_gets_app_context_in_a_worker(self):
        # A Celery worker calls tasks with no Flask context, unlike request handlers.
        @backend.celery.task(name='test.app_context_probe')
        def probe():
            return flask.current_app.name

        self.assertFalse(flask.has_app_context())
        self.assertEqual(probe(), backend.app.name)


if __name__ == '__main__':
    unittest.main()
