import os
import re
import shutil
import sys
import tempfile
import time
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import support

SECRET = "s3cr3t-shell-mail"


def rule_by_name(wf, name):
    for r in wf["rules"]:
        if r["name"] == name:
            return r
    raise KeyError(name)


def unquoted_script_placeholders(script):
    """Placeholders in a rule `script` command must be double-quoted (or the
    single-quoted srr_separator), so paths containing whitespace stay one
    argv element."""
    issues = []
    for m in re.finditer(r"\{[^}]+\}", script):
        token = m.group(0)
        before = script[m.start() - 1] if m.start() > 0 else ""
        after = script[m.end()] if m.end() < len(script) else ""
        if token == "{config.srr_separator}" and before == "'" and after == "'":
            continue
        if before == '"' and after == '"':
            continue
        issues.append(token)
    if "{input}" in script:
        issues.append("{input}")
    return issues


def unquoted_shell_placeholders(shell):
    issues = []
    for m in re.finditer(r"\{[^}]+\}", shell):
        token = m.group(0)
        before = shell[m.start() - 1] if m.start() > 0 else ""
        after = shell[m.end()] if m.end() < len(shell) else ""
        if before == '"' and after == '"':
            continue
        issues.append(token)
    return issues


class ShellRuleTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="shell-"))
        self.work = self.tmp / "work"
        self.work.mkdir()
        self.main_wf = support.load_toml("main.oxoflow")
        self.enc_wf = support.load_toml("main_encode.oxoflow")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def reset_state(self):
        shutil.rmtree(self.tmp / "stub_state", ignore_errors=True)
        for rec in (self.tmp / "smtp-records.jsonl",):
            if rec.exists():
                rec.unlink()

    def run_shell(self, shell, env=None, exe="/bin/sh"):
        scripts_link = self.work / "scripts"
        if not scripts_link.exists():
            scripts_link.symlink_to(support.ROOT / "scripts")
        return support.run_cmd([exe, "-c", shell], cwd=self.work,
                               env=env or support.make_env(self.tmp), timeout=60)

    def test_static_shell_and_script_guards(self):
        for name in ("main.oxoflow", "main_encode.oxoflow"):
            text = (support.ROOT / name).read_text()
            self.assertNotIn("&>", text)
            self.assertNotIn("find 02_read_align", text)
            self.assertNotIn('sender_password = "', text)
            self.assertNotIn("{config.sender_password}", text)
            wf = support.load_toml(name)
            dge = rule_by_name(wf, "DGE_analysis")
            self.assertEqual(set(dge.get("depends_on", [])), {"bamtobw", "build_bam_index"})
        for script in ("clean_encode.py", "dump_sra.py", "merge_reads.py", "get_sra.py",
                       "combine_count.py", "send_mail.py"):
            text = (support.ROOT / "scripts" / script).read_text()
            self.assertNotIn("shell=True", text, script)
            self.assertNotIn("&>", text, script)
        self.assertNotIn("ThreadPoolExecutor", (support.ROOT / "scripts" / "dump_sra.py").read_text())
        # Path placeholders in every rule `script` command are quoted, and the
        # combine_count shell (variable count inputs) quotes its placeholders.
        for wf_name in ("main.oxoflow", "main_encode.oxoflow"):
            wf = support.load_toml(wf_name)
            for rule in wf["rules"]:
                if "script" in rule:
                    self.assertEqual(unquoted_script_placeholders(rule["script"]), [],
                                     f"{wf_name}:{rule['name']}: {rule['script']}")
                if rule["name"] == "combine_count":
                    self.assertIn("shell", rule)
                    self.assertEqual(unquoted_shell_placeholders(rule["shell"]), [],
                                     f"{wf_name}: combine_count shell pointers")
                    self.assertIn('--metadata "{config.metadata}"', rule["shell"])
                    self.assertIn('--output "{output[0]}"', rule["shell"])
                    self.assertIn('--samples-list "{config.samples_list}"', rule["shell"])
        # Mutation self-tests: reverting a quote must fail the guards.
        wf = support.load_toml("main.oxoflow")
        rule = rule_by_name(wf, "get_sra")
        mutated = rule["script"].replace('"{config.metadata}"', "{config.metadata}")
        self.assertNotEqual(mutated, rule["script"])
        self.assertIn("{config.metadata}", unquoted_script_placeholders(mutated))
        rule = rule_by_name(wf, "combine_count")
        mutated_shell = rule["shell"].replace('"{config.metadata}"', "{config.metadata}")
        self.assertNotEqual(mutated_shell, rule["shell"])
        self.assertIn("{config.metadata}", unquoted_shell_placeholders(mutated_shell))

    def test_fastp_paired_and_single_shells_redirection_and_failure_cleanup(self):
        cases = [
            ("main.oxoflow", "data_clean_pair", ["00_raw_data/S1_R1.fq", "00_raw_data/S1_R2.fq"],
             ["01_clean_data/S1_R1.fq", "01_clean_data/S1_R2.fq"]),
            ("main.oxoflow", "data_clean_single", ["00_raw_data/S2.fq"],
             ["01_clean_data/S2.fq"]),
        ]
        for wf_name, rule_name, inputs, outputs in cases:
            with self.subTest(rule=rule_name):
                shutil.rmtree(self.work, ignore_errors=True)
                self.work.mkdir()
                self.reset_state()
                wf = support.load_toml(wf_name)
                rule = rule_by_name(wf, rule_name)
                sample = "S1" if rule_name.endswith("pair") else "S2"
                for path in inputs:
                    p = self.work / path
                    p.parent.mkdir(parents=True, exist_ok=True)
                    p.write_text(f"@{sample}\nACGT\n+\nIIII\n")
                shell = support.shell_for_rule(rule, wf["config"], sample, inputs, outputs, threads=8)
                self.assertNotIn("&>", shell)
                env = support.make_env(self.tmp, extra={"STUB_FASTP_SLEEP": "0.2"})
                start = time.time()
                res = self.run_shell(shell, env)
                self.assertEqual(res.returncode, 0, res.stderr)
                self.assertGreaterEqual(time.time() - start, 0.18)
                for path in outputs:
                    self.assertTrue((self.work / path).is_file(), path)
                log = self.work / "log" / f"{sample}_fastp.log"
                self.assertIn("stub fastp stderr line", log.read_text())
                # Failure injection: stale outputs cleared and partial removed.
                for path in outputs:
                    (self.work / path).parent.mkdir(parents=True, exist_ok=True)
                    (self.work / path).write_text("stale\n")
                fail_env = dict(env, STUB_FASTP_FAIL_SAMPLES=sample, STUB_FASTP_FAIL_PARTIAL="1")
                res = self.run_shell(shell, fail_env)
                self.assertNotEqual(res.returncode, 0)
                for path in outputs:
                    self.assertFalse((self.work / path).exists(), f"stale output left: {path}")
                # Rerun after fixing the failure succeeds and replaces outputs.
                res = self.run_shell(shell, env)
                self.assertEqual(res.returncode, 0, res.stderr)
                for path in outputs:
                    self.assertTrue((self.work / path).is_file())

    def test_dash_executes_rule_shells_without_bash_only_constructs(self):
        dash = shutil.which("dash")
        if not dash:
            self.skipTest("dash not installed")
        wf = self.main_wf
        rule = rule_by_name(wf, "data_clean_pair")
        inputs = ["00_raw_data/S1_R1.fq", "00_raw_data/S1_R2.fq"]
        outputs = ["01_clean_data/S1_R1.fq", "01_clean_data/S1_R2.fq"]
        for path in inputs:
            p = self.work / path
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text("@S1\nACGT\n+\nIIII\n")
        shell = support.shell_for_rule(rule, wf["config"], "S1", inputs, outputs, threads=8)
        env = support.make_env(self.tmp)
        res = self.run_shell(shell, env, exe=dash)
        self.assertEqual(res.returncode, 0, res.stderr)
        for path in outputs:
            self.assertTrue((self.work / path).is_file())
        # Failure path also cleans partial/stale outputs under dash.
        fail_env = dict(env, STUB_FASTP_FAIL_SAMPLES="S1", STUB_FASTP_FAIL_PARTIAL="1")
        res = self.run_shell(shell, fail_env, exe=dash)
        self.assertNotEqual(res.returncode, 0)
        for path in outputs:
            self.assertFalse((self.work / path).exists())
        # DGE shell under dash: cleanup + mail-free branch.
        shutil.rmtree(self.work, ignore_errors=True)
        self.work.mkdir()
        wf, config, rule, inputs, outputs, counts, meta, out, align = self._dge_setup("main.oxoflow")
        shell = support.shell_for_rule(rule, config, "S1", inputs, outputs)
        res = self.run_shell(shell, env, exe=dash)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertTrue(out.is_file())
        self.assertFalse(align.exists())

    def test_star_shells_success_failure_cleanup_and_rerun(self):
        cases = [
            ("main.oxoflow", "align_and_count", "S1",
             ["01_clean_data/S1_R1.fq", "01_clean_data/S1_R2.fq"],
             ["02_read_align/S1_Aligned.sortedByCoord.out.bam",
              "02_read_align/S1_ReadsPerGene.out.tab"]),
            ("main.oxoflow", "align_and_count_single", "S2",
             ["01_clean_data/S2.fq"],
             ["02_read_align/S2_Aligned.sortedByCoord.out.bam",
              "02_read_align/S2_ReadsPerGene.out.tab"]),
        ]
        for wf_name, rule_name, sample, inputs, outputs in cases:
            with self.subTest(rule=rule_name):
                shutil.rmtree(self.work, ignore_errors=True)
                self.work.mkdir()
                self.reset_state()
                wf = support.load_toml(wf_name)
                config = dict(wf["config"])
                index = self.work / "star_index"
                index.mkdir()
                gtf = self.work / "genes.gtf"
                gtf.write_text("")
                config["index"] = str(index)
                config["GTF"] = str(gtf)
                rule = rule_by_name(wf, rule_name)
                for path in inputs:
                    p = self.work / path
                    p.parent.mkdir(parents=True, exist_ok=True)
                    p.write_text("@r\nACGT\n+\nIIII\n")
                shell = support.shell_for_rule(rule, config, sample, inputs, outputs, threads=20)
                env = support.make_env(self.tmp)
                res = self.run_shell(shell, env)
                self.assertEqual(res.returncode, 0, res.stderr)
                for path in outputs:
                    self.assertTrue((self.work / path).is_file())
                self.assertTrue((self.work / "log" / f"{sample}_Log.final.out").is_file())
                tmpdir = self.work / "02_read_align" / f"{sample}__STARtmp"
                self.assertFalse(tmpdir.exists())
                recs = support.load_records(self.tmp / "stub_state", "STAR")
                self.assertEqual(len(recs), 1)
                self.assertEqual(recs[0]["opts"]["--outTmpKeep"], "None")
                # Failure injection removes stale/partial outputs and STARtmp.
                for path in outputs:
                    (self.work / path).write_text("stale\n")
                (self.work / "log" / f"{sample}_Log.final.out").write_text("stale\n")
                tmpdir.mkdir(parents=True, exist_ok=True)
                (tmpdir / "stale").write_text("stale\n")
                fail_env = dict(env, STUB_STAR_FAIL_SAMPLES=sample)
                res = self.run_shell(shell, fail_env)
                self.assertNotEqual(res.returncode, 0)
                for path in outputs:
                    self.assertFalse((self.work / path).exists(), f"stale output left: {path}")
                self.assertFalse((self.work / "log" / f"{sample}_Log.final.out").exists())
                self.assertFalse(tmpdir.exists(), "STAR <prefix>_STARtmp must be cleaned")
                res = self.run_shell(shell, env)
                self.assertEqual(res.returncode, 0, res.stderr)

    def test_bam_index_and_bamtobw_shells_with_genome_size_config(self):
        wf = self.main_wf
        config = dict(wf["config"])
        config["effective_genome_size"] = "1234567"
        bam = self.work / "02_read_align" / "S1_Aligned.sortedByCoord.out.bam"
        bam.parent.mkdir(parents=True)
        bam.write_text("BAM\n")
        bai = Path(str(bam) + ".bai")

        idx_rule = rule_by_name(wf, "build_bam_index")
        idx_shell = support.shell_for_rule(
            idx_rule, config, "S1",
            ["02_read_align/S1_Aligned.sortedByCoord.out.bam"],
            ["02_read_align/S1_Aligned.sortedByCoord.out.bam.bai"], threads=4,
        )
        env = support.make_env(self.tmp)
        # Pre-existing stale index must be removed on failure.
        bai.write_text("stale\n")
        bam.unlink()
        res = self.run_shell(idx_shell, env)
        self.assertNotEqual(res.returncode, 0)
        self.assertFalse(bai.exists())
        bam.write_text("BAM\n")
        res = self.run_shell(idx_shell, env)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertTrue(bai.is_file() and bai.stat().st_size > 0)

        bw_rule = rule_by_name(wf, "bamtobw")
        bw_shell = support.shell_for_rule(
            bw_rule, config, "S1",
            ["02_read_align/S1_Aligned.sortedByCoord.out.bam",
             "02_read_align/S1_Aligned.sortedByCoord.out.bam.bai"],
            ["04_bigwig/S1.bw"], threads=10,
        )
        self.assertIn("1234567", bw_shell)
        res = self.run_shell(bw_shell, env)
        self.assertEqual(res.returncode, 0, res.stderr)
        bw = self.work / "04_bigwig" / "S1.bw"
        self.assertIn("gs=1234567", bw.read_text())
        # Failure injection clears stale bw.
        bw.write_text("stale\n")
        fail_env = dict(env, STUB_BAMTOBW_FAIL_SAMPLES="S1")
        res = self.run_shell(bw_shell, fail_env)
        self.assertNotEqual(res.returncode, 0)
        self.assertFalse(bw.exists())

    def _dge_setup(self, wf_name):
        wf = support.load_toml(wf_name)
        config = dict(wf["config"])
        rule = rule_by_name(wf, "DGE_analysis")
        counts = self.work / "03_merged_counts" / "TESTDATA.tsv"
        counts.parent.mkdir(parents=True)
        counts.write_text("gene\tS1\tS2\nENSG1\t10\t20\n")
        meta = self.work / "TESTDATA.txt"
        meta.write_text("GSM\tgroup\nS1\ttreat\nS2\tcontrol\n")
        config["db_id"] = "TESTDATA"
        config["metadata"] = "TESTDATA.txt"
        out = self.work / "05_DGE_analysis" / "TESTDATA.Rds"
        out.parent.mkdir(parents=True)
        out.write_text("stale-rds\n")
        align = self.work / "02_read_align"
        align.mkdir(parents=True)
        (align / "S1_Aligned.sortedByCoord.out.bam").write_text("BAM\n")
        (align / "S1_Aligned.sortedByCoord.out.bam.bai").write_text("BAI\n")
        inputs = ["03_merged_counts/TESTDATA.tsv", "TESTDATA.txt"]
        outputs = ["05_DGE_analysis/TESTDATA.Rds"]
        return wf, config, rule, inputs, outputs, counts, meta, out, align

    def test_dge_cleanup_failure_and_rerun_for_both_workflows(self):
        for wf_name in ("main.oxoflow", "main_encode.oxoflow"):
            with self.subTest(wf=wf_name):
                shutil.rmtree(self.work, ignore_errors=True)
                self.work.mkdir()
                self.reset_state()
                wf, config, rule, inputs, outputs, counts, meta, out, align = self._dge_setup(wf_name)
                shell = support.shell_for_rule(rule, config, "S1", inputs, outputs)
                env = support.make_env(self.tmp)
                res = self.run_shell(shell, env)
                self.assertEqual(res.returncode, 0, res.stderr)
                self.assertTrue(out.is_file() and out.stat().st_size > 0)
                self.assertFalse(align.exists(), "02_read_align cleanup must run")
                self.assertNotIn("stale-rds", out.read_text())
                recs = support.load_records(self.tmp / "stub_state", "Rscript")
                self.assertEqual(len(recs), 1)
                expected_script = "DESeq2_diff.R" if wf_name == "main.oxoflow" else "DESeq2_diff_encode.R"
                self.assertIn(expected_script, recs[0]["argv"][1])
                # Failure injection: Rscript fails -> no stale Rds, intermediates kept.
                align.mkdir()
                (align / "S1.bam").write_text("BAM\n")
                out.write_text("stale-rds\n")
                fail_env = dict(env, STUB_RSCRIPT_FAIL="1")
                res = self.run_shell(shell, fail_env)
                self.assertNotEqual(res.returncode, 0)
                self.assertFalse(out.exists())
                self.assertTrue(align.exists(), "failed analysis must keep 02_read_align")
                res = self.run_shell(shell, env)
                self.assertEqual(res.returncode, 0, res.stderr)
                self.assertFalse(align.exists())

    def test_dge_mail_branch_uses_file_env_and_no_argv_secret(self):
        for wf_name in ("main.oxoflow", "main_encode.oxoflow"):
            for use_file in (True, False):
                with self.subTest(wf=wf_name, use_file=use_file):
                    shutil.rmtree(self.work, ignore_errors=True)
                    self.work.mkdir()
                    self.reset_state()
                    wf, config, rule, inputs, outputs, counts, meta, out, align = self._dge_setup(wf_name)
                    pw = self.tmp / "smtp.pw"
                    pw.write_text(SECRET + "\n")
                    os.chmod(pw, 0o600)
                    config.update({
                        "mail": True,
                        "sender": "sender@example.com",
                        "mail_to": "to@example.com",
                        "sender_password_file": str(pw) if use_file else "",
                        "sender_password_env": "OXO_SMTP_PASSWORD",
                    })
                    shell = support.shell_for_rule(rule, config, "S1", inputs, outputs)
                    self.assertNotIn(SECRET, shell)
                    extra = {"OXO_TEST_SMTP_MODE": "success"}
                    if not use_file:
                        extra["OXO_SMTP_PASSWORD"] = SECRET
                    env = support.make_env(self.tmp, fake_smtp=True, extra=extra)
                    res = self.run_shell(shell, env)
                    self.assertEqual(res.returncode, 0, res.stderr)
                    self.assertTrue(out.is_file())
                    self.assertFalse(align.exists())
                    rec_path = self.tmp / "smtp-records.jsonl"
                    lines = [line for line in rec_path.read_text().splitlines() if line.strip()]
                    recs = [__import__("json").loads(line) for line in lines]
                    login = [r for r in recs if r["event"] == "login"]
                    self.assertEqual(len(login), 1)
                    self.assertEqual(login[0]["password"], SECRET)
                    for rec in recs:
                        self.assertNotIn(SECRET, " ".join(rec.get("argv", [])))
                    self.assertNotIn(SECRET, res.stdout)
                    self.assertNotIn(SECRET, res.stderr)

    def test_dge_mail_failure_best_effort_and_config_error_strict(self):
        wf_name = "main.oxoflow"
        shutil.rmtree(self.work, ignore_errors=True)
        self.work.mkdir()
        wf, config, rule, inputs, outputs, counts, meta, out, align = self._dge_setup(wf_name)
        pw = self.tmp / "smtp.pw"
        pw.write_text(SECRET + "\n")
        os.chmod(pw, 0o600)
        config.update({
            "mail": True, "sender": "sender@example.com", "mail_to": "to@example.com",
            "sender_password_file": str(pw), "sender_password_env": "OXO_SMTP_PASSWORD",
        })
        shell = support.shell_for_rule(rule, config, "S1", inputs, outputs)
        # Delivery error is caught and best-effort exit 0.
        env = support.make_env(self.tmp, fake_smtp=True,
                               extra={"OXO_TEST_SMTP_MODE": "os_error"})
        res = self.run_shell(shell, env)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertTrue(out.is_file())
        self.assertFalse(align.exists())
        self.assertNotIn(SECRET, res.stdout + res.stderr)
        self.assertNotIn("Traceback", res.stderr)
        # Missing credential config is a strict error (no `|| true` masking).
        shutil.rmtree(self.work, ignore_errors=True)
        self.work.mkdir()
        self.reset_state()
        wf, config, rule, inputs, outputs, counts, meta, out, align = self._dge_setup(wf_name)
        config.update({
            "mail": True, "sender": "sender@example.com", "mail_to": "to@example.com",
            "sender_password_file": "", "sender_password_env": "OXO_SMTP_PASSWORD",
        })
        shell = support.shell_for_rule(rule, config, "S1", inputs, outputs)
        env = support.make_env(self.tmp, fake_smtp=True)
        env.pop("OXO_SMTP_PASSWORD", None)
        res = self.run_shell(shell, env)
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("no SMTP password", res.stderr)
        self.assertFalse((self.tmp / "smtp-records.jsonl").exists())


if __name__ == "__main__":
    unittest.main()
