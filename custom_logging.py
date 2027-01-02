# Copyright William Lees

import logging.handlers
import re
from flask import request
from flask import has_request_context
import sys
from mail_log_handler import FlaskMailLogHandler
from rabbit_log import FlaskRabbitLogHandler

#: The legacy URL-path login (issue #72) carries credentials in the path until clients cut over
#: to the JSON-body endpoint; they are masked here so they never reach application log output.
_LEGACY_LOGIN_CREDENTIALS = re.compile(r'(?<=/api/system/login/)[^/?#]+/[^/?#]+')


def redact_login_credentials(url):
    """Mask the user name and password of a legacy URL-path login URL (issue #72)."""
    return _LEGACY_LOGIN_CREDENTIALS.sub('***/***', url)


class RequestFormatter(logging.Formatter):

    def format(self, record):
        if has_request_context():
            record.url = redact_login_credentials(request.url)
            record.remote_addr = request.remote_addr
            return super().format(record)
        else:
            record.url = ''
            record.remote_addr = ''
            return super().format(record)


formatter = RequestFormatter('--------------------------------\n'
                             '[%(asctime)s] %(levelname)s (%(module)s) :\n'
                             '%(remote_addr)s %(url)s\n%(message)s\n')


def init_logging(app, mail):
    root = logging.getLogger()
    root.setLevel(logging.INFO)

    if app.config['REMOTE_DEBUG']:
        sys.path.append("pycharm-debug-py3k.egg")
        import pydevd
        pydevd.settrace('127.0.0.1', port=30000, stdoutToServer=True, stderrToServer=True)

    if app.config['RABBIT_LOG']:
        mq_handler = FlaskRabbitLogHandler(app.config['RABBIT_URL'], app.config['INSTANCE_NAME'])
        mq_handler.setLevel(logging.ERROR)
        mq_handler.setFormatter(formatter)
        root.addHandler(mq_handler)

    if app.config['MAIL_LOG']:
        mail_handler = FlaskMailLogHandler(mail, app.config['MAIL_USERNAME'], ['william@lees.org.uk'],
                                           'Error from %s' % app.config['INSTANCE'])
        mail_handler.setLevel(logging.ERROR)
        mail_handler.setFormatter(formatter)
        root.addHandler(mail_handler)

    handler = logging.handlers.RotatingFileHandler(app.config['LOGPATH'], maxBytes=1024 * 1024)
    handler.setLevel(int(app.config['LOGLEVEL']))
    handler.setFormatter(formatter)
    app.logger.addHandler(handler)
