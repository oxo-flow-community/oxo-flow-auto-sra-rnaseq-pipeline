#!/usr/bin/env python3
"""Port of the upstream Snakefile send_mail() helper (hardened).

Fidelity note: upstream calls client.quit() in a finally block even when
SMTP_SSL() itself raised (client undefined -> NameError); the port keeps
the notification behavior but exits 0 after reporting delivery failures, so
a failed notification never fails the finished workflow.

Security note: the SMTP password is never accepted on the command line
(process lists / engine logs) and is never stored in the workflow file.
It is read from a host-side 0600 file (`--password-file`) or from the
environment variable named by `--password-env` (default OXO_SMTP_PASSWORD).
Error messages redact the password, and SMTP / socket / timeout errors are
caught and reported without failing the workflow.
"""

import argparse
import os
import smtplib
import stat
import sys
from email.mime.text import MIMEText

DEFAULT_SMTP_SERVER = "smtp.qq.com"
DEFAULT_PASSWORD_ENV = "OXO_SMTP_PASSWORD"
DEFAULT_TIMEOUT = 30.0


def _redact(text, secret):
    text = str(text)
    if secret:
        text = text.replace(str(secret), "***")
    return text


def load_password(password_file: str = "", password_env: str = DEFAULT_PASSWORD_ENV) -> str:
    """Load the SMTP password from a 0600 file or an environment variable."""
    if password_file:
        try:
            st = os.stat(password_file)
        except OSError as exc:
            raise ValueError(
                f"cannot read password file {password_file}: {exc.strerror or exc}"
            ) from exc
        if not stat.S_ISREG(st.st_mode):
            raise ValueError(f"password file is not a regular file: {password_file}")
        if st.st_mode & 0o077:
            raise ValueError(
                f"password file {password_file} must not be group/world accessible (chmod 0600)"
            )
        try:
            with open(password_file, "r", encoding="utf-8") as fh:
                value = fh.read().rstrip("\r\n")
        except OSError as exc:
            raise ValueError(
                f"cannot read password file {password_file}: {exc.strerror or exc}"
            ) from exc
        if not value:
            raise ValueError(f"password file is empty: {password_file}")
        return value

    env_name = password_env or DEFAULT_PASSWORD_ENV
    value = os.environ.get(env_name, "")
    if not value:
        raise ValueError(
            "no SMTP password provided: set sender_password_file to a 0600 file "
            f"or export the {env_name} environment variable"
        )
    return value


def send_mail(subject, content, sender, sender_passwd,
              smtp_server=DEFAULT_SMTP_SERVER, msg_to="xuzhougeng@163.com",
              timeout=DEFAULT_TIMEOUT):
    """Send a plain-text mail; return True on success, False on delivery failure."""
    msg = MIMEText(content, "plain", "utf-8")
    msg["Subject"] = subject
    msg["From"] = sender
    msg["To"] = msg_to

    client = None
    ok = False
    try:
        client = smtplib.SMTP_SSL(smtp_server, smtplib.SMTP_SSL_PORT, timeout=timeout)
        print("connecting mail server successfully")
        client.login(sender, sender_passwd)
        print("loging mail server successfully")
        client.sendmail(sender, msg_to, msg.as_string())
        print("sending mail successfully")
        ok = True
    except (smtplib.SMTPException, OSError, TimeoutError) as exc:
        detail = _redact(f"{type(exc).__name__}: {exc}", sender_passwd)
        print(
            "unable to send mail, check your SMTP server: " + detail,
            file=sys.stderr,
        )
    finally:
        if client is not None:
            try:
                client.quit()
            except (smtplib.SMTPException, OSError, TimeoutError) as exc:
                detail = _redact(f"{type(exc).__name__}: {exc}", sender_passwd)
                print("warning: SMTP quit failed: " + detail, file=sys.stderr)
    return ok


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--subject", required=True)
    p.add_argument("--content", required=True)
    p.add_argument("--sender", required=True)
    p.add_argument("--to", default="xuzhougeng@163.com")
    p.add_argument("--smtp-server", default=DEFAULT_SMTP_SERVER)
    p.add_argument("--timeout", type=float, default=DEFAULT_TIMEOUT)
    p.add_argument("--password-file", default="",
                   help="host-side 0600 file containing the SMTP password")
    p.add_argument("--password-env", default=DEFAULT_PASSWORD_ENV,
                   help="environment variable holding the SMTP password when no file is given")
    return p


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if not str(args.sender).strip() or not str(args.to).strip():
        print("error: sender and recipient must not be empty", file=sys.stderr)
        return 2
    try:
        password = load_password(args.password_file, args.password_env)
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    # Delivery failures (SMTPException/OSError/timeout) are reported by
    # send_mail() and intentionally exit 0: notification is best-effort and
    # must never fail an otherwise successful workflow. Configuration errors
    # (missing/insecure credential source) exit 2 and surface in the rule.
    send_mail(
        args.subject,
        args.content,
        args.sender,
        password,
        smtp_server=args.smtp_server,
        msg_to=args.to,
        timeout=args.timeout,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
