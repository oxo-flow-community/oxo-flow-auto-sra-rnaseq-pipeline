import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import support

SECRET = "s3cr3t-SMTP-pass-42"


def read_smtp_records(tmp_path: Path):
    path = tmp_path / "smtp-records.jsonl"
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


class SendMailTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="sendmail-"))
        self.script = support.ROOT / "scripts" / "send_mail.py"

    def tearDown(self):
        import shutil
        shutil.rmtree(self.tmp, ignore_errors=True)

    def run_mail(self, env, extra=None):
        cmd = [
            sys.executable, str(self.script),
            "--subject", "subject line",
            "--content", "body line",
            "--sender", "sender@example.com",
            "--to", "to@example.com",
        ]
        if extra:
            cmd.extend(extra)
        return support.run_cmd(cmd, cwd=self.tmp, env=env, timeout=30)

    def assert_no_secret(self, result, records):
        self.assertNotIn(SECRET, result.stdout)
        self.assertNotIn(SECRET, result.stderr)
        for rec in records:
            self.assertNotIn(SECRET, " ".join(rec.get("argv", [])))
        self.assertNotIn("Traceback", result.stderr)

    def test_password_file_0600_success(self):
        pw = self.tmp / "smtp.pw"
        pw.write_text(SECRET + "\n", encoding="utf-8")
        os.chmod(pw, 0o600)
        env = support.make_env(self.tmp, fake_smtp=True)
        res = self.run_mail(env, ["--password-file", str(pw), "--timeout", "1.5"])
        self.assertEqual(res.returncode, 0, res.stderr)
        records = read_smtp_records(self.tmp)
        self.assertEqual([r["event"] for r in records], ["connect", "login", "sendmail", "quit"])
        self.assertEqual(records[1]["password"], SECRET)
        self.assertEqual(records[0]["timeout"], 1.5)
        self.assertEqual(records[1]["user"], "sender@example.com")
        self.assertEqual(records[2]["to"], "to@example.com")
        self.assert_no_secret(res, records)
        self.assertIn("sending mail successfully", res.stdout)

    def test_env_password_timeout_is_best_effort(self):
        env = support.make_env(self.tmp, fake_smtp=True, extra={
            "OXO_SMTP_PASSWORD": SECRET,
            "OXO_TEST_SMTP_MODE": "timeout",
        })
        res = self.run_mail(env)
        self.assertEqual(res.returncode, 0, res.stderr)
        records = read_smtp_records(self.tmp)
        self.assertEqual(records[1]["password"], SECRET)
        self.assertIn("TimeoutError", res.stderr)
        self.assert_no_secret(res, records)

    def test_delivery_errors_caught_without_secret_or_traceback(self):
        modes = [
            "smtp_error", "os_error", "connect_os_error", "connect_timeout",
            "send_os_error", "quit_os_error",
        ]
        for mode in modes:
            with self.subTest(mode=mode):
                tmp = Path(tempfile.mkdtemp(prefix="sendmail-mode-"))
                try:
                    env = support.make_env(tmp, fake_smtp=True, extra={
                        "OXO_SMTP_PASSWORD": SECRET,
                        "OXO_TEST_SMTP_MODE": mode,
                    })
                    res = support.run_cmd([
                        sys.executable, str(self.script),
                        "--subject", "s", "--content", "c",
                        "--sender", "sender@example.com", "--to", "to@example.com",
                    ], cwd=tmp, env=env, timeout=30)
                    self.assertEqual(res.returncode, 0, f"{mode}: {res.stderr}")
                    self.assertNotIn(SECRET, res.stdout)
                    self.assertNotIn(SECRET, res.stderr)
                    self.assertNotIn("Traceback", res.stderr)
                    records = read_smtp_records(tmp)
                    self.assertTrue(records, mode)
                    for rec in records:
                        self.assertNotIn(SECRET, " ".join(rec.get("argv", [])))
                finally:
                    import shutil
                    shutil.rmtree(tmp, ignore_errors=True)

    def test_missing_credentials_fail_config_not_silently(self):
        env = support.make_env(self.tmp, fake_smtp=True)
        env.pop("OXO_SMTP_PASSWORD", None)
        res = self.run_mail(env)
        self.assertEqual(res.returncode, 2)
        self.assertIn("no SMTP password", res.stderr)
        self.assertEqual(read_smtp_records(self.tmp), [])

    def test_password_file_world_readable_rejected(self):
        pw = self.tmp / "bad.pw"
        pw.write_text(SECRET + "\n", encoding="utf-8")
        os.chmod(pw, 0o644)
        env = support.make_env(self.tmp, fake_smtp=True)
        res = self.run_mail(env, ["--password-file", str(pw)])
        self.assertEqual(res.returncode, 2)
        self.assertIn("chmod 0600", res.stderr)
        self.assertNotIn(SECRET, res.stderr)
        self.assertEqual(read_smtp_records(self.tmp), [])

    def test_password_file_empty_and_missing_rejected(self):
        env = support.make_env(self.tmp, fake_smtp=True)
        empty = self.tmp / "empty.pw"
        empty.write_text("", encoding="utf-8")
        os.chmod(empty, 0o600)
        res = self.run_mail(env, ["--password-file", str(empty)])
        self.assertEqual(res.returncode, 2)
        self.assertIn("empty", res.stderr)
        res = self.run_mail(env, ["--password-file", str(self.tmp / "nope.pw")])
        self.assertEqual(res.returncode, 2)
        self.assertIn("cannot read password file", res.stderr)
        self.assertEqual(read_smtp_records(self.tmp), [])

    def test_sender_password_flag_not_accepted(self):
        env = support.make_env(self.tmp, fake_smtp=True)
        res = self.run_mail(env, ["--sender-password", SECRET])
        self.assertEqual(res.returncode, 2)
        self.assertNotIn("Traceback", res.stderr)
        self.assertEqual(read_smtp_records(self.tmp), [])


if __name__ == "__main__":
    unittest.main()
