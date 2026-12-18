import os
import re
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import support

SCRIPTS = support.ROOT / "scripts"
HEADER = ["Dataset", "GSE", "GSM", "gene", "method", "celline", "group",
          "group_name", "type", "platform", "SRR", "paired"]
DEP_TO_TOOL = {
    "sra-tools": ["fasterq-dump"],
    "fastp": ["fastp"],
    "star": ["STAR"],
    "samtools": ["samtools"],
    "deeptools": ["bamCoverage"],
    "r-base": ["Rscript"],
}


def env_dependencies(spec_rel: str) -> list:
    deps = []
    for raw in (support.ROOT / spec_rel).read_text(encoding="utf-8").splitlines():
        line = raw.split("#", 1)[0].strip()
        if line.startswith("- "):
            dep = line[2:].strip()
            name = re.split(r"[ =<>!]", dep, maxsplit=1)[0].strip()
            if name:
                deps.append(name)
    return deps


def build_env_bin(root: Path, spec_rel: str) -> Path:
    bin_dir = root / ("bin-" + Path(spec_rel).stem)
    bin_dir.mkdir(parents=True, exist_ok=True)
    for name in ("python", "python3"):
        link = bin_dir / name
        if link.exists() or link.is_symlink():
            link.unlink()
        link.symlink_to(sys.executable)
    present = set(env_dependencies(spec_rel))
    for dep, tools in DEP_TO_TOOL.items():
        if dep not in present:
            continue
        for tool in tools:
            link = bin_dir / tool
            if link.exists() or link.is_symlink():
                link.unlink()
            link.symlink_to(support.STUB_TOOL)
    return bin_dir


def env_only(bin_dir: Path, state: Path, extra=None) -> dict:
    env = {"PATH": str(bin_dir), "STUB_STATE_DIR": str(state)}
    if extra:
        env.update({k: str(v) for k, v in extra.items()})
    return env


class EnvRealisticRecoveryTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="envrec-"))
        self.wf = support.load_toml("main.oxoflow")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def rule(self, name):
        return next(r for r in self.wf["rules"] if r["name"] == name)

    def write_meta(self, work: Path, sample: str, srr: str, paired: str):
        meta = work / "meta.txt"
        support.write_tsv(meta, HEADER, [[
            "D", "GSE1", sample, "G", "ko", "C", "treat", "n", "SRA", "P", srr, paired,
        ]])
        return meta

    def stage(self, work: Path, srrs: list):
        for srr in srrs:
            path = work / "sra" / srr / f"{srr}.sra"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f"SRA:{srr}\n")

    def test_merge_rules_declare_env_with_sra_tools_and_no_leak_count(self):
        expected = "envs/download.yaml"
        for name in ("merge_R1_data", "merge_R2_data", "merge_data"):
            self.assertEqual(self.rule(name)["environment"]["conda"], expected, name)
        download_deps = env_dependencies(expected)
        count_deps = env_dependencies("envs/count.yaml")
        self.assertIn("sra-tools", download_deps)
        self.assertIn("python", download_deps)
        self.assertIn("pandas", download_deps)
        self.assertNotIn("sra-tools", count_deps)
        dl_bin = build_env_bin(self.tmp, expected)
        count_bin = build_env_bin(self.tmp, "envs/count.yaml")
        self.assertTrue(shutil.which("fasterq-dump", path=str(dl_bin)))
        self.assertIsNone(shutil.which("fasterq-dump", path=str(count_bin)))

    def test_each_merge_rule_recovers_under_its_declared_env(self):
        cases = [
            ("merge_R1_data", "1", "PAIRED", "SRR1"),
            ("merge_R2_data", "2", "PAIRED", "SRR1"),
            ("merge_data", "0", "SINGLE", "SRR1"),
        ]
        for idx, (rule_name, read, paired, srr) in enumerate(cases):
            with self.subTest(rule=rule_name):
                work = self.tmp / f"case{idx}"
                work.mkdir()
                meta = self.write_meta(work, "S1", srr, paired)
                self.stage(work, [srr])
                (work / "sra" / "S1.dumped").write_text("ok\n")
                spec = self.rule(rule_name)["environment"]["conda"]
                bin_dir = build_env_bin(self.tmp, spec)
                state = self.tmp / f"state{idx}"
                extra_env = {"STUB_FASTERQ_SLEEP": "0"}
                if read in ("1", "2"):
                    extra_env["STUB_PAIRED_SRRS"] = srr
                env = env_only(bin_dir, state, extra_env)
                out = "00_raw_data/S1_R1.fq" if read == "1" else (
                    "00_raw_data/S1_R2.fq" if read == "2" else "00_raw_data/S1.fq"
                )
                res = support.run_cmd([
                    sys.executable, str(SCRIPTS / "merge_reads.py"),
                    "--metadata", str(meta), "--separator", ",", "--sample", "S1",
                    "--read", read, "--output", out, "--wait-seconds", "5",
                ], cwd=work, env=env)
                self.assertEqual(res.returncode, 0, res.stderr)
                text = (work / out).read_text()
                label = f"{srr}_{read}" if read in ("1", "2") else srr
                self.assertIn(f"@{label}", text)
                self.assertEqual(
                    list((work / "sra").glob(".staging*")), [],
                    "staging directories must be cleaned",
                )
                if read == "0":
                    self.assertFalse((work / "sra" / "S1.dumped").exists())
                    self.assertEqual(list((work / "sra").glob("*.done")), [])
                else:
                    # Only one mate merged so far: marker + sibling remain for R2/R1.
                    self.assertTrue((work / "sra" / "S1.dumped").exists())
                    self.assertTrue((work / "sra" / f"{srr}_2.fastq" if read == "1"
                                     else work / "sra" / f"{srr}_1.fastq").exists())

    def test_recovery_fails_under_count_env_retains_marker_then_download_env_recovers(self):
        work = self.tmp / "negative"
        work.mkdir()
        meta = self.write_meta(work, "S1", "SRR1", "SINGLE")
        self.stage(work, ["SRR1"])
        marker = work / "sra" / "S1.dumped"
        marker.write_text("ok\n")
        count_bin = build_env_bin(self.tmp, "envs/count.yaml")
        state = self.tmp / "neg-state"
        env = env_only(count_bin, state, {"STUB_FASTERQ_SLEEP": "0"})
        res = support.run_cmd([
            sys.executable, str(SCRIPTS / "merge_reads.py"),
            "--metadata", str(meta), "--separator", ",", "--sample", "S1",
            "--read", "0", "--output", "00_raw_data/S1.fq", "--wait-seconds", "1",
        ], cwd=work, env=env)
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("fasterq-dump", res.stderr)
        self.assertTrue(marker.exists(), "failed recovery must retain the dump marker")
        self.assertFalse((work / "sra" / "SRR1.fastq").exists())
        self.assertEqual(list((work / "sra").glob(".staging*")), [])
        # Retry under the declared download env recovers immediately.
        dl_bin = build_env_bin(self.tmp, self.rule("merge_data")["environment"]["conda"])
        env2 = env_only(dl_bin, state, {"STUB_FASTERQ_SLEEP": "0"})
        res = support.run_cmd([
            sys.executable, str(SCRIPTS / "merge_reads.py"),
            "--metadata", str(meta), "--separator", ",", "--sample", "S1",
            "--read", "0", "--output", "00_raw_data/S1.fq", "--wait-seconds", "5",
        ], cwd=work, env=env2)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertTrue((work / "00_raw_data" / "S1.fq").is_file())
        self.assertFalse(marker.exists())


if __name__ == "__main__":
    unittest.main()
