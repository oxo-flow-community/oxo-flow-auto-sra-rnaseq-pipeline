import gzip
import importlib.util
import json
import os
import re
import shutil
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))
import support

SCRIPTS = support.ROOT / "scripts"
ENC_HEADER = ["Experiment_name", "sample", "celline", "gene", "group",
              "R1_file_accession", "R2_file_accession", "runtype",
              "Experiment_group", "DatasetName"]


def parse_combined(path):
    lines = Path(path).read_text(encoding="utf-8").strip().splitlines()
    return lines[0].split("\t"), [line.split("\t") for line in lines[1:]]


def enc_row(sample, r1, r2, runtype="paired-ended"):
    return ["E1", sample, "MCF7", "TP53", "treat", r1, r2, runtype, "E1", "D"]


class CleanEncodeTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="encode-"))
        self.work = self.tmp / "work"
        self.work.mkdir()
        self.env = support.make_env(self.tmp)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def write_inputs(self, accessions):
        raw = self.work / "00_raw_data"
        raw.mkdir(exist_ok=True)
        for acc in accessions:
            with gzip.open(raw / f"{acc}.fastq.gz", "wb") as fh:
                fh.write(f"@RAW:{acc}\nACGT\n+\nIIII\n".encode())

    def write_meta(self, rows):
        meta = self.work / "meta.txt"
        support.write_tsv(meta, ENC_HEADER, rows)
        return meta

    def run_clean(self, meta, sample, mode, env=None):
        cmd = [sys.executable, str(SCRIPTS / "clean_encode.py"),
               "--metadata", str(meta), "--sample", sample, "--mode", mode]
        return support.run_cmd(cmd, cwd=self.work, env=env or self.env)

    def test_clean_encode_spaced_metadata_and_sample_paths(self):
        self.write_inputs(["ENCFF001", "ENCFF002"])
        meta = self.work / "meta data with space.txt"
        support.write_tsv(meta, ENC_HEADER, [enc_row("S1", "ENCFF001", "ENCFF002")])
        res = self.run_clean(meta, "S1", "paired")
        self.assertEqual(res.returncode, 0, res.stderr)
        out1 = self.work / "01_clean_data" / "S1_R1.fq"
        out2 = self.work / "01_clean_data" / "S1_R2.fq"
        self.assertTrue(out1.is_file() and out2.is_file())
        # single mode also accepts the spaced metadata path.
        self.write_inputs(["ENCFF002"])
        meta_single = self.work / "meta single data.txt"
        support.write_tsv(meta_single, ENC_HEADER, [enc_row("S2", "ENCFF002", "", "single-ended")])
        res = self.run_clean(meta_single, "S2", "single")
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertTrue((self.work / "01_clean_data" / "S2.fq").is_file())

    def test_paired_branch_argv_await_and_log_redirection(self):
        self.write_inputs(["ENCFF001", "ENCFF002"])
        meta = self.write_meta([enc_row("S1", "ENCFF001", "ENCFF002")])
        env = dict(self.env, STUB_FASTP_SLEEP="0.3", SHELL="/nonexistent/sh")
        start = time.time()
        res = self.run_clean(meta, "S1", "paired", env)
        elapsed = time.time() - start
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertGreaterEqual(elapsed, 0.25, "fastp must be awaited")
        out1 = self.work / "01_clean_data" / "S1_R1.fq"
        out2 = self.work / "01_clean_data" / "S1_R2.fq"
        self.assertEqual(out1.read_bytes(), gzip.decompress((self.work / "00_raw_data" / "ENCFF001.fastq.gz").read_bytes()))
        self.assertEqual(out2.read_bytes(), gzip.decompress((self.work / "00_raw_data" / "ENCFF002.fastq.gz").read_bytes()))
        log = (self.work / "log" / "S1_fastp.log").read_text()
        self.assertIn("stub fastp done", log)
        self.assertIn("stub fastp stderr line", log)
        self.assertTrue((self.work / "log" / "S1.json").is_file())
        self.assertTrue((self.work / "log" / "S1.html").is_file())
        recs = support.load_records(self.tmp / "stub_state", "fastp")
        self.assertEqual(len(recs), 1)
        opts = recs[0]["opts"]
        self.assertEqual(opts["-i"], "00_raw_data/ENCFF001.fastq.gz")
        self.assertEqual(opts["-I"], "00_raw_data/ENCFF002.fastq.gz")
        self.assertEqual(opts["-o"], "01_clean_data/S1_R1.fq")
        self.assertEqual(opts["-O"], "01_clean_data/S1_R2.fq")
        self.assertEqual(opts["-w"], "8")
        self.assertNotIn("&>", " ".join(recs[0]["argv"]))

    def test_single_branch_and_safe_hyphen_sample(self):
        self.write_inputs(["ENCFF003"])
        meta = self.write_meta([enc_row("ENC-s.1", "ENCFF003", "", "single-ended")])
        res = self.run_clean(meta, "ENC-s.1", "single")
        self.assertEqual(res.returncode, 0, res.stderr)
        out = self.work / "01_clean_data" / "ENC-s.1.fq"
        self.assertTrue(out.is_file() and out.stat().st_size > 0)
        recs = support.load_records(self.tmp / "stub_state", "fastp")
        self.assertEqual(len(recs), 1)
        self.assertNotIn("-I", recs[0]["opts"])
        self.assertNotIn("-O", recs[0]["opts"])
        self.assertTrue((self.work / "log" / "ENC-s.1_fastp.log").is_file())

    def test_shell_metacharacters_rejected_before_fastp(self):
        self.write_inputs(["ENCFF004"])
        meta = self.write_meta([enc_row("S1", "ENCFF004; touch PWNED", "", "single-ended")])
        res = self.run_clean(meta, "S1", "single")
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("invalid R1 accession", res.stderr)
        self.assertFalse((self.work / "PWNED").exists())
        self.assertEqual(support.load_records(self.tmp / "stub_state", "fastp"), [])
        meta = self.write_meta([enc_row("S1", "ENCFF004", "", "single-ended")])
        res = self.run_clean(meta, "../evil", "single")
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("invalid sample", res.stderr)
        self.assertEqual(support.load_records(self.tmp / "stub_state", "fastp"), [])

    def test_early_validation_failure_clears_stale_outputs_and_log(self):
        self.write_inputs(["ENCFF005"])
        meta = self.write_meta([enc_row("S1", "ENCFF005", "", "single-ended")])
        out_dir = self.work / "01_clean_data"
        out_dir.mkdir(parents=True, exist_ok=True)
        paired_outs = [out_dir / "S1_R1.fq", out_dir / "S1_R2.fq"]
        for out in paired_outs:
            out.write_text("stale\n")
        log = self.work / "log" / "S1_fastp.log"
        log.parent.mkdir(parents=True, exist_ok=True)
        log.write_text("stale log\n")
        res = self.run_clean(meta, "S1", "paired")  # runtype mismatch
        self.assertNotEqual(res.returncode, 0)
        for out in paired_outs:
            self.assertFalse(out.exists())
        self.assertFalse(log.exists())
        out = out_dir / "S1.fq"
        out.write_text("stale\n")
        meta = self.write_meta([enc_row("S1", "MISSING", "", "single-ended")])
        res = self.run_clean(meta, "S1", "single")  # input missing
        self.assertNotEqual(res.returncode, 0)
        self.assertFalse(out.exists())

    def test_runtype_mismatch_and_missing_input(self):
        self.write_inputs(["ENCFF005"])
        meta = self.write_meta([enc_row("S1", "ENCFF005", "", "single-ended")])
        res = self.run_clean(meta, "S1", "paired")
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("runtype=", res.stderr)
        meta = self.write_meta([enc_row("S1", "MISSING", "", "single-ended")])
        res = self.run_clean(meta, "S1", "single")
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("input FASTQ not found", res.stderr)
        self.assertEqual(support.load_records(self.tmp / "stub_state", "fastp"), [])

    def test_fastp_failure_removes_stale_and_partial_outputs(self):
        self.write_inputs(["ENCFF006", "ENCFF007"])
        meta = self.write_meta([enc_row("S1", "ENCFF006", "ENCFF007")])
        out_dir = self.work / "01_clean_data"
        out_dir.mkdir()
        (out_dir / "S1_R1.fq").write_text("stale-old\n")
        (out_dir / "S1_R2.fq").write_text("stale-old\n")
        env = dict(self.env, STUB_FASTP_FAIL_SAMPLES="S1", STUB_FASTP_FAIL_PARTIAL="1")
        res = self.run_clean(meta, "S1", "paired", env)
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("fastp failed", res.stderr)
        self.assertFalse((out_dir / "S1_R1.fq").exists())
        self.assertFalse((out_dir / "S1_R2.fq").exists())
        log = self.work / "log" / "S1_fastp.log"
        self.assertTrue(log.is_file())
        self.assertIn("forcing failure", log.read_text())

    def test_fastp_exit_zero_without_output_fails(self):
        self.write_inputs(["ENCFF008"])
        meta = self.write_meta([enc_row("S1", "ENCFF008", "", "single-ended")])
        out = self.work / "01_clean_data" / "S1.fq"
        out.parent.mkdir()
        out.write_text("stale\n")
        env = dict(self.env, STUB_FASTP_EMPTY_SAMPLES="S1")
        res = self.run_clean(meta, "S1", "single", env)
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("did not produce a non-empty output", res.stderr)
        self.assertFalse(out.exists())


class CombineCountTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="combine-"))
        self.work = self.tmp / "work"
        self.work.mkdir()
        self.env = support.make_env(self.tmp)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def write_counts(self, name, rows):
        path = self.work / f"{name}_ReadsPerGene.out.tab"
        with open(path, "w", encoding="utf-8") as fh:
            for gene, c in rows:
                fh.write(f"{gene}\t{c}\t0\t0\n")
        return path

    def run_combine(self, counts, metadata, output):
        cmd = [sys.executable, str(SCRIPTS / "combine_count.py"),
               "--counts", *[str(c) for c in counts],
               "--metadata", str(metadata), "--output", str(output)]
        return support.run_cmd(cmd, cwd=self.work, env=self.env)

    def test_numeric_matrix_output_and_rerun_replace(self):
        c1 = self.write_counts("S1", [("ENSG1", 10), ("ENSG2", 20)])
        c2 = self.write_counts("S2", [("ENSG1", 30), ("ENSG2", 40)])
        meta = self.work / "TESTDATA.txt"
        meta.write_text("GSM\tgroup\nS1\ttreat\nS2\tcontrol\n")
        out = self.work / "03_merged_counts" / "TESTDATA.tsv"
        out.parent.mkdir()
        out.write_text("stale\n")
        res = self.run_combine([c1, c2], meta, out)
        self.assertEqual(res.returncode, 0, res.stderr)
        lines = out.read_text().strip().splitlines()
        header = lines[0].split("\t")
        self.assertEqual(header[0], "0")  # pandas index header (upstream behavior)
        self.assertEqual(set(header[1:]), {"S1", "S2"})
        values = {}
        for line in lines[1:]:
            parts = line.split("\t")
            values[parts[0]] = dict(zip(header[1:], map(int, parts[1:])))
        self.assertEqual(values["ENSG1"], {"S1": 10, "S2": 30})
        self.assertEqual(values["ENSG2"], {"S1": 20, "S2": 40})
        self.assertEqual(list(out.parent.glob("*.tmp.*")), [])
        # Rerun with changed input replaces values atomically.
        c1 = self.write_counts("S1", [("ENSG1", 11), ("ENSG2", 21)])
        res = self.run_combine([c1, c2], meta, out)
        self.assertEqual(res.returncode, 0, res.stderr)
        lines = out.read_text().strip().splitlines()
        header = lines[0].split("\t")
        values = {line.split("\t")[0]: dict(zip(header[1:], map(int, line.split("\t")[1:])))
                  for line in lines[1:]}
        self.assertEqual(values["ENSG1"], {"S1": 11, "S2": 30})
        self.assertEqual(values["ENSG2"], {"S1": 21, "S2": 40})

    def test_combine_counts_dir_samples_list_spaced_paths(self):
        spaced = self.work / "counts dir with space"
        spaced.mkdir()
        for name, rows in (("S1", [("ENSG1", 10), ("ENSG2", 20)]),
                           ("S2", [("ENSG1", 30), ("ENSG2", 40)])):
            with open(spaced / f"{name}_ReadsPerGene.out.tab", "w", encoding="utf-8") as fh:
                for gene, c in rows:
                    fh.write(f"{gene}\t{c}\t0\t0\n")
        out_dir = self.work / "out dir with space"
        meta = self.work / "TEST DATA.txt"
        meta.write_text("GSM\tgroup\nS1\ttreat\nS2\tcontrol\n")
        out = out_dir / "TEST DATA.tsv"
        cmd = [sys.executable, str(SCRIPTS / "combine_count.py"),
               "--counts-dir", str(spaced), "--samples-list", "S1, S2",
               "--metadata", str(meta), "--output", str(out)]
        res = support.run_cmd(cmd, cwd=self.work, env=self.env)
        self.assertEqual(res.returncode, 0, res.stderr)
        header, rows = parse_combined(out)
        self.assertEqual(set(header[1:]), {"S1", "S2"})
        values = {r[0]: dict(zip(header[1:], map(int, r[1:]))) for r in rows}
        self.assertEqual(values["ENSG1"], {"S1": 10, "S2": 30})
        self.assertEqual(values["ENSG2"], {"S1": 20, "S2": 40})
        # Missing --counts and missing --counts-dir/--samples-list fail closed.
        res = support.run_cmd(
            [sys.executable, str(SCRIPTS / "combine_count.py"),
             "--metadata", str(meta), "--output", str(out)], cwd=self.work, env=self.env)
        self.assertNotEqual(res.returncode, 0)

    def test_mismatch_and_missing_inputs_clear_stale_output(self):
        c1 = self.write_counts("S1", [("ENSG1", 10)])
        out = self.work / "03_merged_counts" / "TESTDATA.tsv"
        out.parent.mkdir()
        out.write_text("stale\n")
        meta = self.work / "OTHER.txt"
        meta.write_text("GSM\tgroup\nS1\ttreat\n")
        res = self.run_combine([c1], meta, out)
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("db_id mismatch", res.stderr)
        self.assertFalse(out.exists())
        out.write_text("stale\n")
        meta = self.work / "TESTDATA.txt"
        meta.write_text("GSM\tgroup\nS1\ttreat\n")
        res = self.run_combine([self.work / "missing.tab"], meta, out)
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("count file not found", res.stderr)
        self.assertFalse(out.exists())


class RunBatchConfigTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="batchcfg-"))
        sys.path.insert(0, str(SCRIPTS))
        spec = importlib.util.spec_from_file_location("run_batch", SCRIPTS / "run_batch.py")
        self.mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.mod)
        self.old_env = os.environ.get("OXO_SMTP_PASSWORD")
        os.environ.pop("OXO_SMTP_PASSWORD", None)

    def tearDown(self):
        if self.old_env is None:
            os.environ.pop("OXO_SMTP_PASSWORD", None)
        else:
            os.environ["OXO_SMTP_PASSWORD"] = self.old_env
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_mail_config_requires_file_not_workflow_secret(self):
        cfg = {"mail": True, "sender": "s@example.com", "mail_to": "t@example.com"}
        self.assertFalse(self.mod.check_config(cfg))
        cfg_secret = dict(cfg, sender_password="TOPSECRET")
        self.assertFalse(self.mod.check_config(cfg_secret))
        pw = self.tmp / "pw"
        pw.write_text("secret\n")
        os.chmod(pw, 0o644)
        self.assertFalse(self.mod.check_config(dict(cfg, sender_password_file=str(pw))))
        os.chmod(pw, 0o600)
        self.assertTrue(self.mod.check_config(dict(cfg, sender_password_file=str(pw))))
        self.assertFalse(self.mod.check_config(dict(cfg, sender_password_file=str(self.tmp / "nope"))))
        os.environ["OXO_SMTP_PASSWORD"] = "secret"
        self.assertFalse(self.mod.check_config(cfg))
        os.environ.pop("OXO_SMTP_PASSWORD", None)
        self.assertTrue(self.mod.check_config({"mail": False}))

    def test_srr_separator_config_validated(self):
        self.assertTrue(self.mod.check_config({"mail": False}))
        self.assertTrue(self.mod.check_config({"mail": False, "srr_separator": ";"}))
        self.assertFalse(self.mod.check_config({"mail": False, "srr_separator": ""}))

    def test_check_sra_files_honors_configured_separator(self):
        header = ["Dataset", "GSE", "GSM", "gene", "method", "celline", "group",
                  "group_name", "type", "platform", "SRR", "paired"]
        meta = self.tmp / "meta.txt"
        support.write_tsv(meta, header, [
            ["D", "GSE1", "S1", "G", "ko", "C", "treat", "n", "SRA", "P", "SRR1; SRR2", "PAIRED"],
        ])
        sra_dir = self.tmp / "sra"
        for srr in ("SRR1", "SRR2"):
            path = sra_dir / srr / f"{srr}.sra"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f"SRA:{srr}\n")
        self.assertEqual(self.mod.check_sra_files(str(meta), str(sra_dir), ";"), [])
        missing = self.mod.check_sra_files(str(meta), str(sra_dir))
        self.assertEqual(len(missing), 1)
        self.assertIn("SRR1; SRR2", missing[0])
        # The historical comma-separated default still works.
        meta_comma = self.tmp / "meta_comma.txt"
        support.write_tsv(meta_comma, header, [
            ["D", "GSE1", "S1", "G", "ko", "C", "treat", "n", "SRA", "P", "SRR1,SRR2", "PAIRED"],
        ])
        self.assertEqual(self.mod.check_sra_files(str(meta_comma), str(sra_dir)), [])

    def _fake_oxo(self):
        path = self.tmp / "fake_oxo"
        path.write_text(
            "#!/usr/bin/env python3\n"
            "import json, os, sys\n"
            "argv = sys.argv[1:]\n"
            "log = os.environ.get('FAKE_OXO_LOG')\n"
            "if log:\n"
            "    with open(log, 'a', encoding='utf-8') as fh:\n"
            "        fh.write(json.dumps(argv) + '\\n')\n"
            "if argv and argv[0] == '--version':\n"
            "    print('oxo-flow fake 0.0.0')\n"
            "    sys.exit(0)\n"
            "if argv and argv[0] == 'run':\n"
            "    sys.exit(int(os.environ.get('FAKE_OXO_RUN_EXIT', '0')))\n"
            "sys.exit(2)\n",
            encoding="utf-8",
        )
        os.chmod(path, 0o755)
        return path

    def _run_batch_cli(self, workdir, unfinished, workflow_name, fake_oxo,
                       sra_dir, extra_env=None):
        env = support.make_env(self.tmp)
        env["FAKE_OXO_LOG"] = str(self.tmp / "fake_oxo.log")
        if extra_env:
            env.update(extra_env)
        cmd = [
            sys.executable, str(SCRIPTS / "run_batch.py"), str(unfinished),
            "--workflow", workflow_name, "--root_dir", str(workdir),
            "--oxo", str(fake_oxo), "--sra_dir", str(sra_dir), "--cores", "4",
        ]
        return support.run_cmd(cmd, cwd=workdir, env=env, timeout=60)

    def _oxo_calls(self):
        log = self.tmp / "fake_oxo.log"
        if not log.exists():
            return []
        return [json.loads(line) for line in log.read_text().splitlines() if line.strip()]

    def test_batch_cli_semicolon_separator_runs_and_moves_finished(self):
        workdir = self.tmp / "semi-work"
        workdir.mkdir()
        unfinished = self.tmp / "semi-unfinished"
        unfinished.mkdir()
        header = ["Dataset", "GSE", "GSM", "gene", "method", "celline", "group",
                  "group_name", "type", "platform", "SRR", "paired"]
        support.write_tsv(unfinished / "D1.txt", header, [
            ["D", "GSE1", "S1", "G", "ko", "C", "treat", "n", "SRA", "P", "SRR1; SRR2", "PAIRED"],
        ])
        sra_dir = self.tmp / "semi-sra"
        for srr in ("SRR1", "SRR2"):
            path = sra_dir / srr / f"{srr}.sra"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f"SRA:{srr}\n")
        (workdir / "wf.oxoflow").write_text(
            '[config]\nsrr_separator = ";"\nmail = false\nbark = false\nfeishu = false\n',
            encoding="utf-8",
        )
        res = self._run_batch_cli(
            workdir, unfinished, "wf.oxoflow", self._fake_oxo(), sra_dir,
        )
        self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
        self.assertTrue((workdir / "finished" / "D1.txt").is_file())
        self.assertFalse((unfinished / "D1.txt").exists())
        self.assertIn("Successfully processed: 1", res.stdout)
        self.assertIn("Skipped tasks: 0", res.stdout)
        runs = [call for call in self._oxo_calls() if call and call[0] == "run"]
        self.assertEqual(len(runs), 1)
        self.assertIn("db_id=D1", runs[0])
        self.assertTrue(any(a.startswith("metadata=") and a.endswith("D1.txt") for a in runs[0]))

    def test_run_oxoflow_flags_precede_overrides(self):
        def flags_before_overrides(argv):
            overrides = [
                i for i, arg in enumerate(argv)
                if re.match(r"^[A-Za-z_][A-Za-z0-9_]*=", arg)
            ]
            if not overrides:
                return False
            first = min(overrides)
            return all(
                not arg.startswith("-")
                for i, arg in enumerate(argv)
                if i > first
            )

        fake = self._fake_oxo()
        log = self.tmp / "argv.log"
        env = {"FAKE_OXO_LOG": str(log), "PATH": os.environ.get("PATH", "")}
        with mock.patch.dict(os.environ, env, clear=False):
            ok, err = self.mod.run_oxoflow(
                str(fake), "wf.oxoflow", "meta.txt", "meta", 4,
                timeout=60, profile="slurm", root_dir=str(self.tmp),
            )
        self.assertTrue(ok, err)
        calls = [json.loads(line) for line in log.read_text().splitlines() if line.strip()]
        self.assertEqual(len(calls), 1)
        argv = calls[0]
        self.assertEqual(argv[:3], ["run", "wf.oxoflow", "-j"])
        self.assertTrue(flags_before_overrides(argv), argv)
        self.assertLess(argv.index("-j"), argv.index("metadata=meta.txt"))
        self.assertLess(argv.index("--profile"), argv.index("metadata=meta.txt"))
        self.assertLess(argv.index("--timeout"), argv.index("metadata=meta.txt"))
        # Mutation self-test: the old order would fail the guard.
        self.assertFalse(flags_before_overrides(
            ["run", "wf.oxoflow", "metadata=m.txt", "db_id=m", "-j", "4", "-r", "3"]
        ))

    def test_batch_cli_failed_task_exits_nonzero_and_moves_failed(self):
        workdir = self.tmp / "fail-work"
        workdir.mkdir()
        unfinished = self.tmp / "fail-unfinished"
        unfinished.mkdir()
        header = ["Dataset", "GSE", "GSM", "gene", "method", "celline", "group",
                  "group_name", "type", "platform", "SRR", "paired"]
        support.write_tsv(unfinished / "F1.txt", header, [
            ["D", "GSE1", "S1", "G", "ko", "C", "treat", "n", "SRA", "P", "SRR1", "PAIRED"],
        ])
        sra_dir = self.tmp / "fail-sra"
        path = sra_dir / "SRR1" / "SRR1.sra"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("SRA:SRR1\n")
        (workdir / "wf.oxoflow").write_text(
            '[config]\nsrr_separator = ","\nmail = false\nbark = false\nfeishu = false\n',
            encoding="utf-8",
        )
        res = self._run_batch_cli(
            workdir, unfinished, "wf.oxoflow", self._fake_oxo(), sra_dir,
            extra_env={"FAKE_OXO_RUN_EXIT": "5"},
        )
        self.assertEqual(res.returncode, 1, res.stdout + res.stderr)
        self.assertTrue((workdir / "failed" / "F1.txt").is_file())
        self.assertFalse((unfinished / "F1.txt").exists())
        self.assertIn("Failed tasks: 1", res.stdout)
        self.assertIn("All failed files:", res.stdout)
        self.assertIn("F1.txt", res.stdout)
        runs = [call for call in self._oxo_calls() if call and call[0] == "run"]
        self.assertEqual(len(runs), 1)


if __name__ == "__main__":
    unittest.main()
