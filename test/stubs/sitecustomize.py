"""Test-only sitecustomize: fake smtplib.SMTP_SSL when OXO_TEST_FAKE_SMTP=1.

Loaded only when test/stubs is on PYTHONPATH. Records connection/login/send/quit
events to $OXO_TEST_SMTP_RECORD and simulates success or a configured error.
The real send_mail.py code runs unchanged against this boundary stub.
"""

import json
import os
import smtplib
import sys
import time
import uuid

if os.environ.get("OXO_TEST_FAKE_SMTP") == "1":
    _RECORD = os.environ.get("OXO_TEST_SMTP_RECORD", "")
    _MODE = os.environ.get("OXO_TEST_SMTP_MODE", "success")

    def _record(event, data):
        if not _RECORD:
            return
        rec = {"event": event, "mode": _MODE, "argv": list(sys.argv), "time": time.time()}
        rec.update(data)
        tmp = f"{_RECORD}.{os.getpid()}.{uuid.uuid4().hex}.tmp"
        with open(tmp, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(rec) + "\n")
        with open(_RECORD, "a", encoding="utf-8") as out:
            with open(tmp, "r", encoding="utf-8") as src:
                out.write(src.read())
        try:
            os.remove(tmp)
        except OSError:
            pass

    class _FakeSMTP:
        def __init__(self, host="", port=0, timeout=None, **kwargs):
            _record("connect", {"host": host, "port": port, "timeout": timeout})
            if _MODE == "connect_os_error":
                raise ConnectionRefusedError("fake SMTP connect refused")
            if _MODE == "connect_timeout":
                raise TimeoutError("fake SMTP connect timeout")

        def login(self, user, password):
            _record("login", {"user": user, "password": password})
            if _MODE == "smtp_error":
                raise smtplib.SMTPAuthenticationError(535, b"fake authentication failed")
            if _MODE == "os_error":
                raise ConnectionResetError("fake connection reset")
            if _MODE == "timeout":
                raise TimeoutError("fake SMTP timeout")
            return (235, b"ok")

        def sendmail(self, sender, to, msg):
            _record("sendmail", {"sender": sender, "to": to, "size": len(msg)})
            if _MODE == "send_os_error":
                raise BrokenPipeError("fake send broken pipe")
            return {}

        def quit(self):
            _record("quit", {})
            if _MODE == "quit_os_error":
                raise OSError("fake quit failure")

    smtplib.SMTP_SSL = _FakeSMTP
