import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import support

SCRIPTS = support.ROOT / "scripts"
HEADER = ["Dataset", "GSE", "GSM", "gene", "method", "celline", "group",
          "group_name", "type", "platform", "SRR", "paired"]


def meta_rows(sample, srr, paired="PAIRED"):
    return [["D", "GSE1", sample, "G", "ko", "C", "treat", "n", "SRA", "P", srr, paired]]


def fq_text(srr, side=None):
    label = f"{srr}_{side}" if side else srr
    return f"@{label}\nACGTACGT\n+\nIIIIIIII\n"


def load_script(name):
    sys.path.insert(0, str(SCRIPTS))
    spec = importlib.util.spec_from_file_location(name.replace(".py", ""), SCRIPTS / name)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class GetSraTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="getsra-"))
        self.work = self.tmp / "work"
        self.work.mkdir()
        self.env = support.make_env(self.tmp)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def make_sra(self, srr, base=None):
        base = base or (self.tmp / "staged")
        path = base / srr / f"{srr}.sra"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(f"SRA:{srr}\n", encoding="utf-8")
        return path

    def run_get(self, meta, sra_path=None):
        cmd = [sys.executable, str(SCRIPTS / "get_sra.py"),
               "--metadata", str(meta), "--separator", ","]
        if sra_path is not None:
            cmd += ["--sra-data-path", str(sra_path)]
        return support.run_cmd(cmd, cwd=self.work, env=self.env)

    def test_broken_symlink_retargeted_and_multi_srr(self):
        src1 = self.make_sra("SRR1")
        src2 = self.make_sra("SRR2")
        meta = self.work / "meta.txt"
        support.write_tsv(meta, HEADER, meta_rows("S1", "SRR1, SRR2"))
        out1 = self.work / "sra" / "SRR1" / "SRR1.sra"
        out1.parent.mkdir(parents=True, exist_ok=True)
        os.symlink("/nonexistent/old/target", out1)  # broken symlink
        out2 = self.work / "sra" / "SRR2" / "SRR2.sra"
        out2.parent.mkdir(parents=True, exist_ok=True)
        os.symlink(str(src2), out2)  # valid symlink, check idempotent retarget
        res = self.run_get(meta, self.tmp / "staged")
        self.assertEqual(res.returncode, 0, res.stderr)
        for srr, src in (("SRR1", src1), ("SRR2", src2)):
            out = self.work / "sra" / srr / f"{srr}.sra"
            self.assertTrue(out.is_symlink())
            self.assertEqual(os.path.realpath(out), os.path.realpath(src))
            self.assertEqual(out.read_text(), f"SRA:{srr}\n")

    def test_stale_symlink_retargeted(self):
        old = self.make_sra("SRR1", self.tmp / "old")
        new = self.make_sra("SRR1", self.tmp / "new")
        meta = self.work / "meta.txt"
        support.write_tsv(meta, HEADER, meta_rows("S1", "SRR1"))
        out = self.work / "sra" / "SRR1" / "SRR1.sra"
        out.parent.mkdir(parents=True, exist_ok=True)
        os.symlink(str(old), out)
        res = self.run_get(meta, self.tmp / "new")
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertEqual(os.path.realpath(out), os.path.realpath(new))

    def test_same_path_uses_existing_file(self):
        meta = self.work / "meta.txt"
        support.write_tsv(meta, HEADER, meta_rows("S1", "SRR1"))
        existing = self.work / "sra" / "SRR1" / "SRR1.sra"
        existing.parent.mkdir(parents=True, exist_ok=True)
        existing.write_text("LOCAL\n", encoding="utf-8")
        res = self.run_get(meta, self.work / "sra")
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertFalse(existing.is_symlink())
        self.assertEqual(existing.read_text(), "LOCAL\n")
        self.assertIn("Using existing SRA file", res.stdout)

    def test_missing_source_and_unsafe_id_fail(self):
        meta = self.work / "meta.txt"
        support.write_tsv(meta, HEADER, meta_rows("S1", "SRR404"))
        res = self.run_get(meta, self.tmp / "staged")
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("SRA file not found", res.stderr)
        support.write_tsv(meta, HEADER, meta_rows("S1", "../evil"))
        res = self.run_get(meta, self.tmp / "staged")
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("invalid SRR", res.stderr)


class DumpSraTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="dump-"))
        self.work = self.tmp / "work"
        self.work.mkdir()
        self.env = support.make_env(self.tmp)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def stage(self, srr):
        path = self.work / "sra" / srr / f"{srr}.sra"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(f"SRA:{srr}\n", encoding="utf-8")

    def write_meta(self, rows):
        meta = self.work / "meta.txt"
        support.write_tsv(meta, HEADER, rows)
        return meta

    def run_dump(self, meta, sample, env=None, wait=True):
        cmd = [sys.executable, str(SCRIPTS / "dump_sra.py"),
               "--metadata", str(meta), "--separator", ",", "--sample", sample]
        if wait:
            return support.run_cmd(cmd, cwd=self.work, env=env or self.env)
        return subprocess.Popen(cmd, cwd=str(self.work), env=env or self.env,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    def test_paired_multi_srr_sequential_single_process(self):
        for srr in ("SRR1", "SRR2"):
            self.stage(srr)
        meta = self.write_meta(meta_rows("S1", "SRR1,SRR2"))
        env = dict(self.env, STUB_PAIRED_SRRS="SRR1,SRR2", STUB_FASTERQ_SLEEP="0.15")
        res = self.run_dump(meta, "S1", env)
        self.assertEqual(res.returncode, 0, res.stderr)
        for srr in ("SRR1", "SRR2"):
            self.assertIn(f"@{srr}_1", (self.work / "sra" / f"{srr}_1.fastq").read_text())
            self.assertIn(f"@{srr}_2", (self.work / "sra" / f"{srr}_2.fastq").read_text())
        marker = self.work / "sra" / "S1.dumped"
        self.assertEqual(marker.read_text(), "ok\n")
        records = support.load_records(self.tmp / "stub_state", "fasterq-dump")
        self.assertEqual(len(records), 2)
        self.assertEqual(support.max_overlap(records), 1, "one worker per rule instance")

    def test_single_end_output_shape(self):
        self.stage("SRR3")
        meta = self.write_meta(meta_rows("S2", "SRR3", paired="SINGLE"))
        res = self.run_dump(meta, "S2")
        self.assertEqual(res.returncode, 0, res.stderr)
        out = self.work / "sra" / "SRR3.fastq"
        self.assertTrue(out.is_file())
        self.assertIn("@SRR3", out.read_text())
        self.assertTrue((self.work / "sra" / "S2.dumped").is_file())

    def test_two_rule_instances_never_exceed_global_cap_two(self):
        for srr in ("SRR1", "SRR2", "SRR3", "SRR4"):
            self.stage(srr)
        meta = self.write_meta(
            meta_rows("S1", "SRR1,SRR2") + meta_rows("S2", "SRR3,SRR4")
        )
        env = dict(self.env, STUB_PAIRED_SRRS="SRR1,SRR2,SRR3,SRR4",
                   STUB_FASTERQ_SLEEP="0.3")
        p1 = self.run_dump(meta, "S1", env, wait=False)
        p2 = self.run_dump(meta, "S2", env, wait=False)
        out1, err1 = p1.communicate(timeout=60)
        out2, err2 = p2.communicate(timeout=60)
        self.assertEqual(p1.returncode, 0, err1.decode())
        self.assertEqual(p2.returncode, 0, err2.decode())
        records = support.load_records(self.tmp / "stub_state", "fasterq-dump")
        self.assertEqual(len(records), 4)
        self.assertLessEqual(
            support.max_overlap(records), 2,
            "two sequential per-rule dumps must stay within limit_dump=2",
        )
        self.assertTrue((self.work / "sra" / "S1.dumped").is_file())
        self.assertTrue((self.work / "sra" / "S2.dumped").is_file())

    def test_failure_and_exit_zero_no_output_leave_no_stale_or_marker(self):
        self.stage("SRR1")
        meta = self.write_meta(meta_rows("S1", "SRR1"))
        (self.work / "sra" / "SRR1_1.fastq").write_text("stale\n")
        (self.work / "sra" / "S1.dumped").write_text("ok\n")
        env = dict(self.env, STUB_FASTERQ_FAIL_SRRS="SRR1")
        res = self.run_dump(meta, "S1", env)
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("fasterq-dump failed", res.stderr)
        self.assertFalse((self.work / "sra" / "SRR1_1.fastq").exists())
        self.assertFalse((self.work / "sra" / "S1.dumped").exists())
        env = dict(self.env, STUB_FASTERQ_EMPTY_SRRS="SRR1")
        res = self.run_dump(meta, "S1", env)
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("no non-empty FASTQ", res.stderr)
        self.assertFalse((self.work / "sra" / "S1.dumped").exists())

    def test_early_validation_failure_clears_marker(self):
        (self.work / "sra").mkdir(parents=True, exist_ok=True)
        marker = self.work / "sra" / "S1.dumped"
        marker.write_text("ok\n")
        meta = self.write_meta(meta_rows("S2", "SRR2"))
        res = self.run_dump(meta, "S1")
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("not found in metadata", res.stderr)
        self.assertFalse(marker.exists())

    def test_unknown_sample_and_bad_srr_rejected(self):
        meta = self.write_meta(meta_rows("S1", "SRR1"))
        res = self.run_dump(meta, "NOPE")
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("not found in metadata", res.stderr)
        meta2 = self.write_meta(meta_rows("S1", "bad/id"))
        res = self.run_dump(meta2, "S1")
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("invalid SRR", res.stderr)


class MergeReadsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="merge-"))
        self.work = self.tmp / "work"
        self.work.mkdir()
        self.env = support.make_env(self.tmp)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def stage_paired(self, sample, srrs, marker=True):
        contents = {}
        for i, srr in enumerate(srrs):
            for side in ("1", "2"):
                path = self.work / "sra" / f"{srr}_{side}.fastq"
                path.parent.mkdir(parents=True, exist_ok=True)
                text = f"@{srr}_{side}\nREAD{i}{side}\n+\nIIII\n"
                path.write_text(text)
                contents[(srr, side)] = text
        if marker:
            (self.work / "sra" / f"{sample}.dumped").write_text("ok\n")
        return contents

    def write_meta(self, sample, srr, paired="PAIRED"):
        meta = self.work / "meta.txt"
        support.write_tsv(meta, HEADER, meta_rows(sample, srr, paired))
        return meta

    def run_merge(self, meta, sample, read, output, extra=None, env=None):
        cmd = [sys.executable, str(SCRIPTS / "merge_reads.py"),
               "--metadata", str(meta), "--separator", ",", "--sample", sample,
               "--read", read, "--output", output]
        if extra:
            cmd.extend(extra)
        return support.run_cmd(cmd, cwd=self.work, env=env or self.env)

    def test_paired_merge_content_then_cleanup_and_marker_invalidation(self):
        contents = self.stage_paired("S1", ["SRR1", "SRR2"])
        meta = self.write_meta("S1", "SRR1,SRR2")
        res = self.run_merge(meta, "S1", "1", "00_raw_data/S1_R1.fq")
        self.assertEqual(res.returncode, 0, res.stderr)
        out = self.work / "00_raw_data" / "S1_R1.fq"
        expected = contents[("SRR1", "1")] + contents[("SRR2", "1")]
        self.assertEqual(out.read_text(), expected)
        self.assertEqual(out.stat().st_size, len(expected))
        self.assertFalse((self.work / "sra" / "SRR1_1.fastq").exists())
        self.assertFalse((self.work / "sra" / "SRR2_1.fastq").exists())
        # _2 inputs are untouched, so the shared dump marker stays until R2
        # consumes them.
        self.assertTrue((self.work / "sra" / "SRR1_2.fastq").exists())
        self.assertTrue((self.work / "sra" / "S1.dumped").exists())
        res = self.run_merge(meta, "S1", "2", "00_raw_data/S1_R2.fq")
        self.assertEqual(res.returncode, 0, res.stderr)
        out2 = self.work / "00_raw_data" / "S1_R2.fq"
        self.assertEqual(out2.read_text(), contents[("SRR1", "2")] + contents[("SRR2", "2")])
        self.assertFalse((self.work / "sra" / "S1.dumped").exists())
        self.assertEqual(list((self.work / "00_raw_data").glob("*.tmp*")), [])

    def test_single_end_merge_read_zero(self):
        for srr in ("SRR5", "SRR6"):
            path = self.work / "sra" / f"{srr}.fastq"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f"@{srr}\nSE\n+\nII\n")
        meta = self.write_meta("S3", "SRR5,SRR6", paired="SINGLE")
        res = self.run_merge(meta, "S3", "0", "00_raw_data/S3.fq")
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertEqual(
            (self.work / "00_raw_data" / "S3.fq").read_text(),
            "@SRR5\nSE\n+\nII\n@SRR6\nSE\n+\nII\n",
        )
        self.assertFalse((self.work / "sra" / "SRR5.fastq").exists())
        self.assertFalse((self.work / "sra" / "SRR6.fastq").exists())

    def test_interrupted_copy_is_atomic_and_resume_path_works(self):
        self.stage_paired("S1", ["SRR1", "SRR2"])
        meta = self.write_meta("S1", "SRR1,SRR2")
        mod = load_script("merge_reads.py")
        real_copy = shutil.copyfileobj
        calls = {"n": 0}

        def interrupted(src, dst, length=0):
            calls["n"] += 1
            dst.write(b"@partial")
            raise OSError("injected interruption during copy")

        old_cwd = os.getcwd()
        os.chdir(self.work)
        old_argv = sys.argv
        try:
            sys.argv = ["merge_reads.py", "--metadata", str(meta), "--sample", "S1",
                        "--read", "1", "--output", "00_raw_data/S1_R1.fq"]
            shutil.copyfileobj = interrupted
            with self.assertRaises(SystemExit) as ctx:
                mod.main()
            self.assertNotEqual(ctx.exception.code, 0)
        finally:
            shutil.copyfileobj = real_copy
            sys.argv = old_argv
            os.chdir(old_cwd)
        out = self.work / "00_raw_data" / "S1_R1.fq"
        self.assertFalse(out.exists(), "no partial final output after interruption")
        self.assertEqual(list((self.work / "00_raw_data").glob("*.tmp.*")), [])
        self.assertTrue((self.work / "sra" / "SRR1_1.fastq").exists())
        self.assertTrue((self.work / "sra" / "SRR2_1.fastq").exists())
        self.assertTrue((self.work / "sra" / "S1.dumped").exists(), "marker intact")
        # Rerun succeeds after interruption.
        res = self.run_merge(meta, "S1", "1", "00_raw_data/S1_R1.fq")
        self.assertEqual(res.returncode, 0, res.stderr)
        first = out.read_bytes()
        self.assertTrue(first)
        # Merge R2 too, then verify the marker was invalidated and dump can
        # regenerate the consumed inputs for a rerun.
        res = self.run_merge(meta, "S1", "2", "00_raw_data/S1_R2.fq")
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertFalse((self.work / "sra" / "S1.dumped").exists())
        # Regenerate via the real dump script with stubs.
        for srr in ("SRR1", "SRR2"):
            path = self.work / "sra" / srr / f"{srr}.sra"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("SRA\n")
        dump_env = dict(self.env, STUB_PAIRED_SRRS="SRR1,SRR2", STUB_FASTERQ_SLEEP="0")
        dump_cmd = [sys.executable, str(SCRIPTS / "dump_sra.py"),
                    "--metadata", str(meta), "--separator", ",", "--sample", "S1"]
        res = support.run_cmd(dump_cmd, cwd=self.work, env=dump_env)
        self.assertEqual(res.returncode, 0, res.stderr)
        expected2 = (
            (self.work / "sra" / "SRR1_1.fastq").read_bytes()
            + (self.work / "sra" / "SRR2_1.fastq").read_bytes()
        )
        res = self.run_merge(meta, "S1", "1", "00_raw_data/S1_R1.fq")
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertEqual(out.read_bytes(), expected2)
        res = self.run_merge(meta, "S1", "2", "00_raw_data/S1_R2.fq")
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertFalse((self.work / "sra" / "S1.dumped").exists())

    def test_stale_marker_with_missing_fastqs_self_heals(self):
        path = self.work / "sra" / "SRR1" / "SRR1.sra"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("SRA\n")
        (self.work / "sra" / "S1.dumped").write_text("ok\n")
        self.assertFalse((self.work / "sra" / "SRR1.fastq").exists())
        meta = self.write_meta("S1", "SRR1", paired="SINGLE")
        env = dict(self.env, STUB_FASTERQ_SLEEP="0")
        cmd = [sys.executable, str(SCRIPTS / "merge_reads.py"),
               "--metadata", str(meta), "--separator", ",", "--sample", "S1",
               "--read", "0", "--output", "00_raw_data/S1.fq",
               "--wait-seconds", "2", "--poll-seconds", "0.05"]
        res = support.run_cmd(cmd, cwd=self.work, env=env)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("regenerating via sample-locked staging recovery", res.stderr)
        out = self.work / "00_raw_data" / "S1.fq"
        self.assertTrue(out.is_file() and out.stat().st_size > 0)
        self.assertFalse((self.work / "sra" / "S1.dumped").exists())
        records = support.load_records(self.tmp / "stub_state", "fasterq-dump")
        self.assertEqual(len(records), 1)

    def test_missing_inputs_without_marker_times_out(self):
        meta = self.write_meta("S1", "SRR1")
        res = self.run_merge(meta, "S1", "1", "00_raw_data/S1_R1.fq",
                             ["--wait-seconds", "0.2", "--poll-seconds", "0.05"])
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("never appeared", res.stderr)

    def stage_sra_archives(self, srrs):
        for srr in srrs:
            path = self.work / "sra" / srr / f"{srr}.sra"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f"SRA:{srr}\n")

    def test_stale_output_cleared_on_early_validation_failure(self):
        meta = self.write_meta("S1", "SRR1", paired="PAIRED")
        out = self.work / "00_raw_data" / "S1_R1.fq"
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("stale-output\n")
        res = self.run_merge(meta, "S1", "0", "00_raw_data/S1_R1.fq")
        self.assertNotEqual(res.returncode, 0)
        self.assertFalse(out.exists(), "stale merged output must be cleared on validation failure")

    def test_recovery_failure_retains_marker_and_retries(self):
        self.stage_sra_archives(["SRR1"])
        meta = self.write_meta("S1", "SRR1", paired="SINGLE")
        (self.work / "sra" / "S1.dumped").write_text("ok\n")
        fail_env = dict(self.env, STUB_FASTERQ_FAIL_SRRS="SRR1", STUB_FASTERQ_SLEEP="0")
        res = self.run_merge(meta, "S1", "0", "00_raw_data/S1.fq", env=fail_env)
        self.assertNotEqual(res.returncode, 0)
        self.assertTrue((self.work / "sra" / "S1.dumped").exists(), "marker must survive failed recovery")
        self.assertFalse((self.work / "sra" / "SRR1.fastq").exists())
        self.assertEqual(list((self.work / "sra").glob(".staging*")), [])
        # Next attempt retries recovery immediately from the retained marker.
        env = dict(self.env, STUB_FASTERQ_SLEEP="0")
        res = self.run_merge(meta, "S1", "0", "00_raw_data/S1.fq")
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertEqual((self.work / "00_raw_data" / "S1.fq").read_text(), fq_text("SRR1"))
        self.assertFalse((self.work / "sra" / "S1.dumped").exists())
        self.assertEqual(list((self.work / "sra").glob("*.done")), [])
        self.assertEqual(list((self.work / "sra").glob(".staging*")), [])

    def test_concurrent_paired_recovery_serializes_and_preserves_outputs(self):
        self.stage_sra_archives(["SRR1", "SRR2"])
        meta = self.write_meta("S1", "SRR1,SRR2")
        (self.work / "sra" / "S1.dumped").write_text("ok\n")
        env = dict(self.env, STUB_PAIRED_SRRS="SRR1,SRR2", STUB_FASTERQ_SLEEP="0.15")
        cmd1 = [sys.executable, str(SCRIPTS / "merge_reads.py"), "--metadata", str(meta),
                "--separator", ",", "--sample", "S1", "--read", "1",
                "--output", "00_raw_data/S1_R1.fq", "--wait-seconds", "5"]
        cmd2 = [sys.executable, str(SCRIPTS / "merge_reads.py"), "--metadata", str(meta),
                "--separator", ",", "--sample", "S1", "--read", "2",
                "--output", "00_raw_data/S1_R2.fq", "--wait-seconds", "5"]
        p1 = subprocess.Popen(cmd1, cwd=str(self.work), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        p2 = subprocess.Popen(cmd2, cwd=str(self.work), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        _, err1 = p1.communicate(timeout=60)
        _, err2 = p2.communicate(timeout=60)
        self.assertEqual(p1.returncode, 0, err1.decode())
        self.assertEqual(p2.returncode, 0, err2.decode())
        out1 = self.work / "00_raw_data" / "S1_R1.fq"
        out2 = self.work / "00_raw_data" / "S1_R2.fq"
        self.assertEqual(out1.read_text(), fq_text("SRR1", "1") + fq_text("SRR2", "1"))
        self.assertEqual(out2.read_text(), fq_text("SRR1", "2") + fq_text("SRR2", "2"))
        recs = support.load_records(self.tmp / "stub_state", "fasterq-dump")
        self.assertEqual(len(recs), 2, "one sample-locked recovery, not one per mate")
        self.assertLessEqual(support.max_overlap(recs), 1)
        self.assertEqual(list((self.work / "sra").glob("*.fastq")), [])
        self.assertEqual(list((self.work / "sra").glob("*.dumped")), [])
        self.assertEqual(list((self.work / "sra").glob("*.done")), [])
        self.assertEqual(list((self.work / "sra").glob(".staging*")), [])

    def test_recovery_skips_consumed_sibling_and_leaves_no_orphan_mate(self):
        self.stage_sra_archives(["SRR1"])
        meta = self.write_meta("S1", "SRR1")
        (self.work / "sra" / "S1.dumped").write_text("ok\n")
        (self.work / "sra" / "S1.merge2.done").write_text("ok\n")
        env = dict(self.env, STUB_PAIRED_SRRS="SRR1", STUB_FASTERQ_SLEEP="0")
        res = support.run_cmd([
            sys.executable, str(SCRIPTS / "merge_reads.py"), "--metadata", str(meta),
            "--separator", ",", "--sample", "S1", "--read", "1",
            "--output", "00_raw_data/S1_R1.fq", "--wait-seconds", "5",
        ], cwd=self.work, env=env)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertEqual((self.work / "00_raw_data" / "S1_R1.fq").read_text(), fq_text("SRR1", "1"))
        self.assertEqual(list((self.work / "sra").glob("*.fastq")), [], "must not publish orphan _2")
        self.assertEqual(list((self.work / "sra").glob("*.dumped")), [])
        self.assertEqual(list((self.work / "sra").glob("*.done")), [])

    def test_concurrent_recovery_does_not_clobber_existing_sibling_mate(self):
        self.stage_sra_archives(["SRR1", "SRR2"])
        meta = self.write_meta("S1", "SRR1,SRR2")
        (self.work / "sra" / "S1.dumped").write_text("ok\n")
        mate2 = {}
        for srr in ("SRR1", "SRR2"):
            text = f"@{srr}_2\nEXISTINGMATE\n+\nIIII\n"
            (self.work / "sra" / f"{srr}_2.fastq").write_text(text)
            mate2[srr] = text
        env = dict(self.env, STUB_PAIRED_SRRS="SRR1,SRR2", STUB_FASTERQ_SLEEP="0.2")
        cmd1 = [sys.executable, str(SCRIPTS / "merge_reads.py"), "--metadata", str(meta),
                "--separator", ",", "--sample", "S1", "--read", "1",
                "--output", "00_raw_data/S1_R1.fq", "--wait-seconds", "5"]
        cmd2 = [sys.executable, str(SCRIPTS / "merge_reads.py"), "--metadata", str(meta),
                "--separator", ",", "--sample", "S1", "--read", "2",
                "--output", "00_raw_data/S1_R2.fq", "--wait-seconds", "5"]
        p1 = subprocess.Popen(cmd1, cwd=str(self.work), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        p2 = subprocess.Popen(cmd2, cwd=str(self.work), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        _, err1 = p1.communicate(timeout=60)
        _, err2 = p2.communicate(timeout=60)
        self.assertEqual(p1.returncode, 0, err1.decode())
        self.assertEqual(p2.returncode, 0, err2.decode())
        self.assertEqual(
            (self.work / "00_raw_data" / "S1_R1.fq").read_text(),
            fq_text("SRR1", "1") + fq_text("SRR2", "1"),
        )
        self.assertEqual(
            (self.work / "00_raw_data" / "S1_R2.fq").read_text(),
            mate2["SRR1"] + mate2["SRR2"],
        )
        self.assertEqual(list((self.work / "sra").glob("*.fastq")), [])
        self.assertEqual(list((self.work / "sra").glob("*.dumped")), [])
        self.assertEqual(list((self.work / "sra").glob("*.done")), [])

    def test_waiters_never_see_partial_final_fastq_during_recovery(self):
        self.stage_sra_archives(["SRR1"])
        meta = self.write_meta("S1", "SRR1", paired="SINGLE")
        (self.work / "sra" / "S1.dumped").write_text("ok\n")
        env = dict(self.env, STUB_FASTERQ_PARTIAL_SLEEP="0.4", STUB_FASTERQ_SLEEP="0")
        cmd = [sys.executable, str(SCRIPTS / "merge_reads.py"), "--metadata", str(meta),
               "--separator", ",", "--sample", "S1", "--read", "0",
               "--output", "00_raw_data/S1.fq", "--wait-seconds", "5"]
        proc = subprocess.Popen(cmd, cwd=str(self.work), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        final = self.work / "sra" / "SRR1.fastq"
        saw_absent = False
        while proc.poll() is None:
            if final.exists():
                # Final paths are only published by atomic rename after verify.
                self.assertEqual(final.read_text(), fq_text("SRR1"))
                break
            saw_absent = True
            time.sleep(0.02)
        _, err = proc.communicate(timeout=60)
        self.assertEqual(proc.returncode, 0, err.decode())
        self.assertTrue(saw_absent, "final FASTQ should not be visible before recovery publication")
        self.assertEqual((self.work / "00_raw_data" / "S1.fq").read_text(), fq_text("SRR1"))
        self.assertEqual(list((self.work / "sra").glob(".staging*")), [])

    def test_metadata_mismatches_and_invalid_sample_rejected(self):
        meta = self.write_meta("S1", "SRR1", paired="PAIRED")
        res = self.run_merge(meta, "S1", "0", "00_raw_data/S1.fq")
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("single-end merge", res.stderr)
        meta = self.write_meta("S2", "SRR2", paired="SINGLE")
        res = self.run_merge(meta, "S2", "1", "00_raw_data/S2_R1.fq")
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("paired-end merge", res.stderr)
        res = self.run_merge(meta, "../bad", "1", "00_raw_data/x.fq")
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("invalid sample", res.stderr)


if __name__ == "__main__":
    unittest.main()
