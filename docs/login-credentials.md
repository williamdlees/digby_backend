# Login credentials transport

Issue [#72](https://github.com/williamdlees/digby_backend/issues/72) moved login credential
submission out of the URL path. URLs are recorded in web-server and proxy access logs, browser
history, and other request metadata, so credentials carried in a URL can leak outside the
application. This document records the supported transports, their shared contract, and the log
redaction each layer is responsible for.

## Transports

Two transports are accepted while clients cut over; the contract is identical on both, pinned by
`tests/unit/test_system_auth.py` through `LoginContractMixin`:

| Transport | Status | Notes |
| --- | --- | --- |
| `POST /api/system/login` with a JSON body `{"username": ..., "password": ...}` | Current | Credentials travel in the request body, never in the URL. |
| `GET /api/system/login/<username>/<password>` | Legacy, kept for cutover | Credentials travel in the URL path. Removal will be raised as a separate request once cutover is complete; until then it stays supported and contract-tested. |

The JSON-body endpoint answers `400` with a `{"message": ...}` body when the request carries no
JSON body, or when `username`/`password` are missing or not strings. A credential pair the
configuration does not accept answers `401` with `Unrecognised user name or password` on both
transports; an unknown username is indistinguishable from a wrong password. A successful login
answers `200` with the same fields on both transports: `msg`, `username`, `access_token`,
`access_token_lifetime`, `refresh_token`, `refresh_token_lifetime`, plus the access-token cookie.

Serve both transports over HTTPS only; the body is protected by TLS, and so is the legacy URL.

## Application logs

Application log records that carry a request URL are produced by the `RequestFormatter` in
`custom_logging.py`. It redacts the credentials of a legacy URL-path login URL
(`/api/system/login/<username>/<password>`) to `***/***` before they are written, so a password
never reaches the file, mail, or broker log handlers through that path. The JSON-body endpoint
keeps credentials out of the URL entirely, and request bodies are not logged by the application.
`LoginCredentialLoggingTests` pins both halves of this.

## Proxy and web-server logs

Access logs written by the web server or WSGI server (for example nginx or gunicorn) record the
request line, including the URL path, and sit outside the application, so the formatter's
redaction does not reach them:

- **While the legacy URL-path transport exists**, its access-log lines contain the credentials in
  plain text. Deployments must redact them at the proxy/web-server layer — for example, rewriting
  `/api/system/login/` request lines in the access-log format — or restrict access-log retention
  until cutover is complete.
- **After cutover**, once the legacy transport is removed (a separate request), no credential
  appears in any URL, and no URL-based redaction is required. JSON request bodies are not part of
  any standard access-log format.
