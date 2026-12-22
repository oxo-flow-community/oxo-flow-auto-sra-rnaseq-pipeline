import csv
import gzip
import json
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import support

SECRET_FILE = "file-SMTP-secret-77"
HEADER = ["Dataset", "GSE", "GSM", "gene", "method", "celline", "group",
          "group_name", "type", "platform", "SRR", "paired"]
ENC_HEADER = ["Experiment_name", "sample", "celline", "gene", "group",
              "R1_file_accession", "R2_file_accession", "runtype",
              "Experiment_group", "DatasetName"]


def main_metadata():
    rows = [
        ["D", "GSE1", "PAIRED1", "G", "ko", "C", "treat", "n", "SRA", "P", "SRR9000001,SRR9000002", "PAIRED"],
        ["D", "GSE1", "PAIRED2", "G", "ko", "C", "control", "n", "SRA", "P", "SRR9000003,SRR9000004", "PAIRED"],
        ["D", "GSE1", "SINGLE1", "G", "ko", "C", "treat", "n", "SRA", "P", "SRR9000005", "SINGLE"],
    ]
    text = "\t".join(HEADER) + "\n" + "".join("\t".join(r) + "\n" for r in rows)
    return text, ["SRR9000001", "SRR9000002", "SRR9000003", "SRR9000004", "SRR9000005"]


def encode_metadata():
    rows = [
        ["E1", "ENCsample001", "MCF7", "TP53", "treat", "ENCFF000001", "ENCFF000002", "paired-ended", "E1", "D"],
        ["E1", "ENCsample003", "MCF7", "TP53", "control", "ENCFF000005", "", "single-ended", "E1", "D"],
    ]
    text = "\t".join(ENC_HEADER) + "\n" + "".join("\t".join(r) + "\n" for r in rows)
    return text, ["ENCFF000001", "ENCFF000002", "ENCFF000005"]


def parse_tsv(path):
    lines = path.read_text(encoding="utf-8").strip().splitlines()
    header = lines[0].split("\t")
    return header, [line.split("\t") for line in lines[1:]]


def check_tree_no_secret(root: Path, secret: str):
    secret_b = secret.encode()
    for path in root.rglob("*"):
        if path.is_file() and not path.is_symlink():
            data = path.read_bytes()
            if secret_b in data:
                raise AssertionError(f"secret leaked into {path}")


def engine_envvars(env: dict) -> dict:
    """Test controls that must be declared as rule envvars for the engine.

    oxo-flow strips arbitrary host environment variables from rule processes,
    so the transformed test workflow carries these non-secret controls.
    """
    prefixes = ("STUB_", "OXO_TEST_", "PYTHONPATH")
    return {k: v for k, v in env.items() if k.startswith(prefixes)}


class EngineStaticGuardTests(unittest.TestCase):
    def test_dge_dependency_guard_mutation_selftest(self):
        for name in ("main.oxoflow", "main_encode.oxoflow"):
            wf = support.load_toml(name)
            dge = next(r for r in wf["rules"] if r["name"] == "DGE_analysis")
            ok = set(dge.get("depends_on", [])) >= {"bamtobw", "build_bam_index"}
            self.assertTrue(ok, name)
            mutated = json.loads(json.dumps(wf))
            mdge = next(r for r in mutated["rules"] if r["name"] == "DGE_analysis")
            mdge.pop("depends_on", None)
            mutated_ok = set(mdge.get("depends_on", [])) >= {"bamtobw", "build_bam_index"}
            self.assertFalse(mutated_ok, "mutation self-test: removing depends_on must fail guard")

    def test_encode_fixture_readable_and_bare_accessions(self):
        import pandas as pd
        df = pd.read_csv(support.ROOT / "test" / "fixtures" / "metadata" / "ENCODE_example.txt", sep="\t")
        self.assertEqual(
            list(df.columns),
            ENC_HEADER,
        )
        self.assertEqual(set(df["sample"]), {"ENCsample001", "ENCsample002", "ENCsample003"})
        self.assertTrue(df["R1_file_accession"].notna().all())
        self.assertTrue((df.loc[df["runtype"] == "paired-ended", "R2_file_accession"].str.len() > 0).all())

    def test_default_config_metadata_db_id_and_sample_groups_consistent(self):
        # Shipped defaults must be runnable without editing: db_id equals the
        # metadata file stem (combine_count's contract), and [[sample_groups]]
        # matches the metadata sample column and its routing column.
        route_column = {"main.oxoflow": "paired", "main_encode.oxoflow": "runtype"}
        sample_column = {"main.oxoflow": "GSM", "main_encode.oxoflow": "sample"}

        def defaults_consistent(name, wf):
            config = wf["config"]
            meta_rel = config["metadata"]
            expected_db = os.path.basename(meta_rel)
            if expected_db.endswith(".txt"):
                expected_db = expected_db[: -len(".txt")]
            if config["db_id"] != expected_db:
                return False
            meta_path = support.ROOT / meta_rel
            if not meta_path.is_file():
                return False
            with open(meta_path, newline="", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            if not rows:
                return False
            samples_in_meta = [row[sample_column[name]].strip() for row in rows]
            if len(samples_in_meta) != len(set(samples_in_meta)):
                return False
            grouped = {}
            for group in wf["sample_groups"]:
                for sample in group["samples"]:
                    if sample in grouped:
                        return False
                    grouped[sample] = group
            if set(grouped) != set(samples_in_meta):
                return False
            for row in rows:
                group = grouped[row[sample_column[name]].strip()]
                route_value = row[route_column[name]].strip()
                if group.get("metadata", {}).get(route_column[name]) != route_value:
                    return False
            return True

        for name in ("main.oxoflow", "main_encode.oxoflow"):
            wf = support.load_toml(name)
            self.assertTrue(defaults_consistent(name, wf),
                            f"{name}: shipped metadata/db_id/sample_groups defaults are inconsistent")
        # Mutation self-test: the historical stale db_id must fail the guard.
        main_wf = support.load_toml("main.oxoflow")
        stale = json.loads(json.dumps(main_wf))
        stale["config"]["db_id"] = "D21122"
        self.assertFalse(defaults_consistent("main.oxoflow", stale))
        drifted = json.loads(json.dumps(main_wf))
        drifted["sample_groups"][0]["samples"].pop()
        self.assertFalse(defaults_consistent("main.oxoflow", drifted))

    def test_align_concurrency_config_and_docs_consistent(self):
        def align_config_ok(wf):
            if wf.get("resource_groups", {}).get("limit_align", {}).get("max") != 2:
                return False
            for rule_name in ("align_and_count", "align_and_count_single"):
                rule = next((r for r in wf["rules"] if r["name"] == rule_name), None)
                if rule is None:
                    return False
                if rule.get("resources", {}).get("groups", {}).get("limit_align") != 1:
                    return False
            return True

        for name in ("main.oxoflow", "main_encode.oxoflow"):
            wf = support.load_toml(name)
            self.assertTrue(align_config_ok(wf), f"{name}: limit_align max=2 with 1 unit per align rule")
            text = (support.ROOT / name).read_text(encoding="utf-8")
            self.assertNotIn("ONE align at a time", text)
            self.assertNotIn("Serialized,", text)
        main_text = (support.ROOT / "main.oxoflow").read_text(encoding="utf-8")
        self.assertIn("At most 2 concurrent STARs", main_text)

        # Mutation self-tests: a serialized cap or an overclaiming rule fails.
        main_wf = support.load_toml("main.oxoflow")
        serialized = json.loads(json.dumps(main_wf))
        serialized["resource_groups"]["limit_align"]["max"] = 1
        self.assertFalse(align_config_ok(serialized))
        overclaim = json.loads(json.dumps(main_wf))
        align = next(r for r in overclaim["rules"] if r["name"] == "align_and_count")
        align["resources"]["groups"]["limit_align"] = 2
        self.assertFalse(align_config_ok(overclaim))

    def test_srr_separator_quoted_in_all_script_invocations(self):
        quoted_token = "'{config.srr_separator}'"

        def occurrences(wf):
            total = 0
            for rule in wf["rules"]:
                script = rule.get("script", "")
                total += script.count("{config.srr_separator}")
            return total

        def all_quoted(wf):
            for rule in wf["rules"]:
                script = rule.get("script", "")
                if "{config.srr_separator}" in script.replace(quoted_token, ""):
                    return False
            return True

        expected = {"main.oxoflow": 5, "main_encode.oxoflow": 0}
        for name, count in expected.items():
            wf = support.load_toml(name)
            self.assertEqual(occurrences(wf), count, name)
            self.assertTrue(all_quoted(wf), f"{name}: unquoted {{config.srr_separator}}")
        # Mutation self-test: reverting the quoting must fail the guard.
        main_wf = support.load_toml("main.oxoflow")
        mutated = json.loads(json.dumps(main_wf))
        rule = next(r for r in mutated["rules"] if quoted_token in r.get("script", ""))
        rule["script"] = rule["script"].replace(quoted_token, "{config.srr_separator}")
        self.assertFalse(all_quoted(mutated))


class EnginePlanTests(unittest.TestCase):
    def setUp(self):
        self.oxo = support.engine_path()
        if not self.oxo:
            self.skipTest("oxo-flow engine not available (set OXO=/path/to/oxo-flow)")
        self.tmp = Path(tempfile.mkdtemp(prefix="engine-plan-"))
        self.env = support.make_env(self.tmp)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_validate_lint_dryrun_debug_both_workflows(self):
        for wf in ("main.oxoflow", "main_encode.oxoflow"):
            wf_path = str(support.ROOT / wf)
            with self.subTest(wf=wf):
                res = support.run_cmd([self.oxo, "validate", wf_path], cwd=self.tmp, env=self.env)
                self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
                res = support.run_cmd([self.oxo, "lint", wf_path], cwd=self.tmp, env=self.env)
                self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
                res = support.run_cmd([self.oxo, "dry-run", wf_path], cwd=self.tmp, env=self.env)
                self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
                self.assertRegex(res.stdout + res.stderr, r"would (execute|run)")
                res = support.run_cmd([self.oxo, "debug", wf_path], cwd=self.tmp, env=self.env)
                self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
                out = res.stdout + res.stderr
                self.assertNotIn("{sample}", out)
                self.assertNotIn("{config.", out)
        # DGE must depend on every BAM consumer instance in the expanded DAG.
        res = support.run_cmd([self.oxo, "debug", str(support.ROOT / "main.oxoflow")],
                              cwd=self.tmp, env=self.env)
        self.assertEqual(res.returncode, 0, res.stderr)
        out = res.stdout + res.stderr
        dge_block = out.split("── Rule: DGE_analysis ──", 1)[1]
        deps_line = next(line for line in dge_block.splitlines() if "Dependencies:" in line)
        deps = json.loads(deps_line.split("Dependencies:", 1)[1].strip())
        self.assertTrue(any(d.startswith("bamtobw_") for d in deps), deps)
        self.assertTrue(any(d.startswith("build_bam_index_") for d in deps), deps)
        # All 6 sample instances of each consumer are dependencies.
        self.assertEqual(sum(d.startswith("bamtobw_") for d in deps), 6, deps)
        self.assertEqual(sum(d.startswith("build_bam_index_") for d in deps), 6, deps)
        res = support.run_cmd([self.oxo, "debug", str(support.ROOT / "main_encode.oxoflow")],
                              cwd=self.tmp, env=self.env)
        self.assertEqual(res.returncode, 0, res.stderr)
        out = res.stdout + res.stderr
        dge_block = out.split("── Rule: DGE_analysis ──", 1)[1]
        deps_line = next(line for line in dge_block.splitlines() if "Dependencies:" in line)
        deps = json.loads(deps_line.split("Dependencies:", 1)[1].strip())
        self.assertTrue(any(d.startswith("bamtobw_") for d in deps), deps)
        self.assertTrue(any(d.startswith("build_bam_index_") for d in deps), deps)

    def test_slurm_profile_dryrun(self):
        res = support.run_cmd(
            [self.oxo, "dry-run", str(support.ROOT / "main.oxoflow"), "--profile", "slurm"],
            cwd=self.tmp, env=self.env,
        )
        self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
        self.assertIn("Applied config values from profile 'slurm'", res.stdout + res.stderr)


class EngineRunTests(unittest.TestCase):
    def setUp(self):
        self.oxo = support.engine_path()
        if not self.oxo:
            self.skipTest("oxo-flow engine not available (set OXO=/path/to/oxo-flow)")
        self.tmp = Path(tempfile.mkdtemp(prefix="engine-run-"))

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def run_engine(self, workdir, workflow, args, env, timeout=180):
        cmd = [
            self.oxo, "run", workflow, "-j", "8",
            "--max-threads", "64", "--max-memory", "65536",
            "--skip-env-setup", "--rerun", "--no-report-snapshot",
        ]
        for key, value in args.items():
            cmd.extend(["--arg", f"{key}={value}"])
        return support.run_cmd(cmd, cwd=workdir, env=env, timeout=timeout)

    def setup_main(self, fail_sample=None, bam_delay="1.5", fq_delay="0.3"):
        tmp = self.tmp / "main"
        tmp.mkdir()
        text, srrs = main_metadata()
        staged = tmp / "staged_sra"
        for srr in srrs:
            path = staged / srr / f"{srr}.sra"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f"SRA:{srr}\n")
        index = tmp / "star_index"
        index.mkdir()
        gtf = tmp / "genes.gtf"
        gtf.write_text("")
        pw = tmp / "smtp.pw"
        pw.write_text(SECRET_FILE + "\n")
        os.chmod(pw, 0o600)
        extra = {
            "STUB_PAIRED_SRRS": "SRR9000001,SRR9000002,SRR9000003,SRR9000004",
            "STUB_FASTERQ_SLEEP": fq_delay,
            "STUB_FASTP_SLEEP": "0.05",
            "STUB_STAR_SLEEP": "0.05",
            "STUB_SAMTOOLS_SLEEP": "0.02",
            "STUB_BAMTOBW_SLEEP": bam_delay,
            "STUB_RSCRIPT_SLEEP": "0.02",
            "OXO_TEST_SMTP_MODE": "success",
        }
        if fail_sample:
            extra["STUB_FASTP_FAIL_SAMPLES"] = fail_sample
            extra["STUB_FASTP_FAIL_PARTIAL"] = "1"
        env = support.make_env(tmp, fake_smtp=True, extra=extra)
        work, wf, meta = support.prepare_engine_workdir(
            tmp, "main.oxoflow", {"cohort": ["PAIRED1", "PAIRED2"], "single": ["SINGLE1"]},
            "TESTDATA.txt", text, envvars=engine_envvars(env),
        )
        args = {
            "metadata": str(meta),
            "db_id": "TESTDATA",
            "sra_data_path": str(staged),
            "index": str(index),
            "GTF": str(gtf),
            "effective_genome_size": "7654321",
            "mail": "true",
            "sender": "sender@example.com",
            "mail_to": "to@example.com",
            "sender_password_file": str(pw),
        }
        return tmp, work, wf, args, env, pw

    def test_main_workflow_parallel_cleanup_concurrency_mail_and_rerun(self):
        tmp, work, wf, args, env, pw = self.setup_main()
        res = self.run_engine(work, wf, args, env)
        self.assertEqual(res.returncode, 0, res.stdout[-4000:] + "\n" + res.stderr[-4000:])
        # Artifacts and cleanup.
        rds = work / "05_DGE_analysis" / "TESTDATA.Rds"
        self.assertTrue(rds.is_file() and rds.stat().st_size > 0)
        self.assertIn("RDS:scripts/DESeq2_diff.R", rds.read_text())
        self.assertFalse((work / "02_read_align").exists(), "DGE terminal cleanup")
        # Documented output contract for oxo-flow 0.38.0: the raw/clean
        # intermediates persist after success (temp_output is not pruned);
        # only 02_read_align is removed by DGE_analysis.
        for name in ("PAIRED1_R1.fq", "PAIRED1_R2.fq", "PAIRED2_R1.fq",
                     "PAIRED2_R2.fq", "SINGLE1.fq"):
            self.assertTrue((work / "00_raw_data" / name).is_file(), name)
            self.assertTrue((work / "01_clean_data" / name).is_file(), name)
        # Wildcard benchmark paths are not materialized by 0.38.0; timings
        # live in the checkpoint benchmarks map.
        bench_dir = work / "benchmark" / "STAR"
        self.assertTrue(bench_dir.is_dir())
        self.assertEqual(list(bench_dir.iterdir()), [])
        ckpt = json.loads((work / ".oxo-flow" / "checkpoint.json").read_text())
        align_bench = [
            v for k, v in ckpt.get("benchmarks", {}).items()
            if k.startswith("align_and_count")
        ]
        self.assertEqual(len(align_bench), 3, ckpt.get("benchmarks"))
        self.assertTrue(all(isinstance(v.get("wall_time_secs"), (int, float))
                            for v in align_bench), align_bench)
        for sample in ("PAIRED1", "PAIRED2", "SINGLE1"):
            bw = work / "04_bigwig" / f"{sample}.bw"
            self.assertTrue(bw.is_file(), f"missing bigwig {sample}")
            self.assertIn(f"gs=7654321", bw.read_text())
            self.assertIn(sample, bw.read_text())
            self.assertTrue((work / "log" / f"{sample}_fastp.log").is_file())
            self.assertIn("stub fastp", (work / "log" / f"{sample}_fastp.log").read_text())
            self.assertTrue((work / "log" / f"{sample}_Log.final.out").is_file())
        header, rows = parse_tsv(work / "03_merged_counts" / "TESTDATA.tsv")
        self.assertEqual(header[0], "0")
        self.assertEqual(set(header[1:]), {"PAIRED1", "PAIRED2", "SINGLE1"})
        values = {r[0]: dict(zip(header[1:], map(int, r[1:]))) for r in rows}
        for sample in ("PAIRED1", "PAIRED2", "SINGLE1"):
            self.assertEqual(values["ENSG000001"][sample], 10)
            self.assertEqual(values["ENSG000002"][sample], 20)
            self.assertEqual(values["ENSG000003"][sample], 30)
        self.assertEqual(list((work / "sra").glob("*.dumped")), [])
        self.assertEqual(list((work / "sra").glob("*.fastq")), [])
        self.assertEqual(list((work / "sra").glob("*.done")), [])
        self.assertEqual(list((work / "sra").glob(".staging*")), [])
        self.assertEqual(list((work / "00_raw_data").glob("*.tmp*")), [])
        # Stub evidence.
        state = tmp / "stub_state"
        fq = support.load_records(state, "fasterq-dump")
        self.assertEqual(len(fq), 5)
        self.assertLessEqual(support.max_overlap(fq), 2, "dump cap enforced across rule instances")
        self.assertGreaterEqual(support.max_overlap(fq), 1)
        fastp = support.load_records(state, "fastp")
        self.assertEqual(len(fastp), 3)
        bw = support.load_records(state, "bamCoverage")
        self.assertEqual(len(bw), 3)
        self.assertTrue(all(r.get("bam_after") and r.get("bai_after") for r in bw), bw)
        smtp = [json.loads(line) for line in (tmp / "smtp-records.jsonl").read_text().splitlines()]
        login = [r for r in smtp if r["event"] == "login"]
        self.assertEqual(len(login), 1)
        self.assertEqual(login[0]["password"], SECRET_FILE)
        for rec in smtp:
            self.assertNotIn(SECRET_FILE, " ".join(rec.get("argv", [])))
        check_tree_no_secret(work, SECRET_FILE)
        self.assertNotIn(SECRET_FILE, res.stdout + res.stderr)

        # Rerun from a clean state via --rerun must be stable and clean.
        first_rds = rds.read_bytes()
        first_bw = (work / "04_bigwig" / "PAIRED1.bw").read_bytes()
        res = self.run_engine(work, wf, args, env)
        self.assertEqual(res.returncode, 0, res.stdout[-4000:] + "\n" + res.stderr[-4000:])
        self.assertEqual(rds.read_bytes(), first_rds)
        self.assertEqual((work / "04_bigwig" / "PAIRED1.bw").read_bytes(), first_bw)
        self.assertFalse((work / "02_read_align").exists())
        self.assertEqual(list((work / "sra").glob("*.dumped")), [])
        self.assertEqual(list((work / "sra").glob("*.done")), [])
        self.assertEqual(list((work / "sra").glob(".staging*")), [])
        fq = support.load_records(state, "fasterq-dump")
        self.assertEqual(len(fq), 10)
        self.assertLessEqual(support.max_overlap(fq), 2)

    def test_main_failure_injection_and_rerun_recovery(self):
        tmp, work, wf, args, env, pw = self.setup_main(
            fail_sample="PAIRED1", bam_delay="0.2", fq_delay="0.02",
        )
        res = self.run_engine(work, wf, args, env)
        self.assertNotEqual(res.returncode, 0)
        self.assertFalse((work / "01_clean_data" / "PAIRED1_R1.fq").exists())
        self.assertFalse((work / "01_clean_data" / "PAIRED1_R2.fq").exists())
        self.assertFalse((work / "05_DGE_analysis" / "TESTDATA.Rds").exists())
        self.assertFalse((work / "04_bigwig" / "PAIRED1.bw").exists())
        # Rerun without the injected failure succeeds. The test envvars live
        # in the transformed workflow (engine strips host env), so remove the
        # injected failure lines before the rerun.
        wf_path = work / wf
        text = wf_path.read_text()
        for key in ("STUB_FASTP_FAIL_SAMPLES", "STUB_FASTP_FAIL_PARTIAL"):
            text = "\n".join(
                line for line in text.splitlines() if not line.startswith(f"{key} = ")
            )
        wf_path.write_text(text)
        res = self.run_engine(work, wf, args, env)
        self.assertEqual(res.returncode, 0, res.stdout[-4000:] + "\n" + res.stderr[-4000:])
        self.assertTrue((work / "05_DGE_analysis" / "TESTDATA.Rds").is_file())
        for sample in ("PAIRED1", "PAIRED2", "SINGLE1"):
            self.assertTrue((work / "04_bigwig" / f"{sample}.bw").is_file())
        self.assertFalse((work / "02_read_align").exists())

    def _prepare_unmodified_workflow(self, tmp: Path, source_name: str, envvars: dict):
        work = tmp / "work"
        work.mkdir(parents=True, exist_ok=True)
        shutil.copytree(support.ROOT / "scripts", work / "scripts")
        text = support.strip_conda_envs((support.ROOT / source_name).read_text(encoding="utf-8"))
        text = support.inject_rule_envvars(text, envvars)
        (work / source_name).write_text(text, encoding="utf-8")
        return work

    def test_spaced_paths_through_full_engine_run(self):
        """Metadata, SRA root, references, output dirs and mail files all
        contain spaces: the quoted rule commands must keep every path as one
        argv element (regression for the unquoted script placeholders)."""
        tmp = self.tmp / "dir with spaces"
        tmp.mkdir()
        text, srrs = main_metadata()
        staged = tmp / "staged sra root"
        for srr in srrs:
            path = staged / srr / f"{srr}.sra"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f"SRA:{srr}\n")
        index = tmp / "star index"
        index.mkdir()
        gtf = tmp / "genes file.gtf"
        gtf.write_text("")
        pw = tmp / "smtp pass.txt"
        pw.write_text(SECRET_FILE + "\n")
        os.chmod(pw, 0o600)
        extra = {
            "STUB_PAIRED_SRRS": "SRR9000001,SRR9000002,SRR9000003,SRR9000004",
            "STUB_FASTERQ_SLEEP": "0.02",
            "STUB_FASTP_SLEEP": "0.02",
            "STUB_STAR_SLEEP": "0.02",
            "STUB_SAMTOOLS_SLEEP": "0.02",
            "STUB_BAMTOBW_SLEEP": "0.02",
            "STUB_RSCRIPT_SLEEP": "0.02",
            "OXO_TEST_SMTP_MODE": "success",
        }
        env = support.make_env(tmp, fake_smtp=True, extra=extra)
        work, wf, meta = support.prepare_engine_workdir(
            tmp, "main.oxoflow", {"cohort": ["PAIRED1", "PAIRED2"], "single": ["SINGLE1"]},
            "TEST DATA.txt", text, envvars=engine_envvars(env),
        )
        self.assertIn(" ", str(meta))
        args = {
            "metadata": str(meta),
            "db_id": "TEST DATA",
            "sra_data_path": str(staged),
            "index": str(index),
            "GTF": str(gtf),
            "effective_genome_size": "7654321",
            "mail": "true",
            "sender": "sender@example.com",
            "mail_to": "to@example.com",
            "sender_password_file": str(pw),
        }
        res = self.run_engine(work, wf, args, env)
        self.assertEqual(res.returncode, 0, res.stdout[-4000:] + "\n" + res.stderr[-4000:])
        counts = work / "03_merged_counts" / "TEST DATA.tsv"
        self.assertTrue(counts.is_file(), f"spaced count matrix missing; stderr: {res.stderr[-1000:]}")
        header, rows = parse_tsv(counts)
        self.assertEqual(set(header[1:]), {"PAIRED1", "PAIRED2", "SINGLE1"})
        values = {r[0]: dict(zip(header[1:], map(int, r[1:]))) for r in rows}
        self.assertEqual(values["ENSG000001"]["PAIRED1"], 10)
        rds = work / "05_DGE_analysis" / "TEST DATA.Rds"
        self.assertTrue(rds.is_file() and rds.stat().st_size > 0)
        self.assertFalse((work / "02_read_align").exists())
        for sample in ("PAIRED1", "PAIRED2", "SINGLE1"):
            self.assertTrue((work / "04_bigwig" / f"{sample}.bw").is_file(), sample)
        # 00_raw_data/ and 01_clean_data/ survive a successful engine run
        # (oxo-flow 0.38.0 does not prune temp_output); 02_read_align was
        # removed by DGE_analysis.
        for name in ("PAIRED1_R1.fq", "PAIRED1_R2.fq", "PAIRED2_R1.fq",
                     "PAIRED2_R2.fq", "SINGLE1.fq"):
            self.assertTrue((work / "00_raw_data" / name).is_file(), name)
            self.assertTrue((work / "01_clean_data" / name).is_file(), name)

    def test_main_shipped_default_config_engine_run_through_combine_count(self):
        tmp = self.tmp / "defaults"
        tmp.mkdir()
        wf_cfg = support.load_toml("main.oxoflow")["config"]
        meta_rel = wf_cfg["metadata"]
        db_id = wf_cfg["db_id"]
        fixture = support.ROOT / meta_rel
        with open(fixture, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        gsms = [row["GSM"].strip() for row in rows]
        srrs = [row["SRR"].strip() for row in rows]
        self.assertTrue(gsms and srrs)
        staged = tmp / "staged_sra"
        for srr in srrs:
            path = staged / srr / f"{srr}.sra"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f"SRA:{srr}\n")
        index = tmp / "star_index"
        index.mkdir()
        gtf = tmp / "genes.gtf"
        gtf.write_text("")
        extra = {
            "STUB_PAIRED_SRRS": ",".join(srrs),
            "STUB_FASTERQ_SLEEP": "0.02",
            "STUB_FASTP_SLEEP": "0.02",
            "STUB_STAR_SLEEP": "0.02",
            "STUB_SAMTOOLS_SLEEP": "0.01",
            "STUB_BAMTOBW_SLEEP": "0.02",
            "STUB_RSCRIPT_SLEEP": "0.01",
        }
        env = support.make_env(tmp, extra=extra)
        work = self._prepare_unmodified_workflow(tmp, "main.oxoflow", engine_envvars(env))
        meta_path = work / meta_rel
        meta_path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(fixture, meta_path)
        # Leave [config] metadata and db_id at their shipped defaults; only
        # host-specific reference paths are overridden.
        args = {
            "sra_data_path": str(staged),
            "index": str(index),
            "GTF": str(gtf),
            "effective_genome_size": "7654321",
        }
        res = self.run_engine(work, "main.oxoflow", args, env)
        self.assertEqual(res.returncode, 0, res.stdout[-4000:] + "\n" + res.stderr[-4000:])
        counts = work / "03_merged_counts" / f"{db_id}.tsv"
        self.assertTrue(counts.is_file(), f"shipped default combine_count output missing: {counts}")
        header, body = parse_tsv(counts)
        self.assertEqual(header[0], "0")
        self.assertEqual(set(header[1:]), set(gsms))
        values = {row[0]: dict(zip(header[1:], map(int, row[1:]))) for row in body}
        for gene, expected in (("ENSG000001", 10), ("ENSG000002", 20), ("ENSG000003", 30)):
            self.assertEqual(
                {sample: values[gene][sample] for sample in gsms},
                {sample: expected for sample in gsms},
                gene,
            )
        rds = work / "05_DGE_analysis" / f"{db_id}.Rds"
        self.assertTrue(rds.is_file() and rds.stat().st_size > 0)
        self.assertTrue(rds.read_text().startswith("RDS:scripts/DESeq2_diff.R:"))
        self.assertFalse((work / "02_read_align").exists())

    def test_main_align_limit_align_two_enforced(self):
        tmp = self.tmp / "aligncap"
        tmp.mkdir()
        header = ["Dataset", "GSE", "GSM", "gene", "method", "celline", "group",
                  "group_name", "type", "platform", "SRR", "paired"]
        rows = []
        srrs = []
        for i in range(3):
            srr = f"SRR910000{i + 1}"
            srrs.append(srr)
            rows.append(["D", "GSE1", f"S{i + 1}", "G", "ko", "C",
                         "treat" if i < 2 else "control", "n", "SRA", "P",
                         srr, "PAIRED"])
        text = "\t".join(header) + "\n" + "".join("\t".join(r) + "\n" for r in rows)
        staged = tmp / "staged_sra"
        for srr in srrs:
            path = staged / srr / f"{srr}.sra"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f"SRA:{srr}\n")
        index = tmp / "star_index"
        index.mkdir()
        gtf = tmp / "genes.gtf"
        gtf.write_text("")
        extra = {
            "STUB_PAIRED_SRRS": ",".join(srrs),
            "STUB_FASTERQ_SLEEP": "0.02",
            "STUB_FASTP_SLEEP": "0.02",
            "STUB_STAR_SLEEP": "2.5",
            "STUB_SAMTOOLS_SLEEP": "0.01",
            "STUB_BAMTOBW_SLEEP": "0.02",
            "STUB_RSCRIPT_SLEEP": "0.01",
        }
        env = support.make_env(tmp, extra=extra)
        work, wf, meta = support.prepare_engine_workdir(
            tmp, "main.oxoflow", {"cohort": ["S1", "S2", "S3"]},
            "ALIGNCAP.txt", text, envvars=engine_envvars(env),
        )
        args = {
            "metadata": str(meta),
            "db_id": "ALIGNCAP",
            "sra_data_path": str(staged),
            "index": str(index),
            "GTF": str(gtf),
            "effective_genome_size": "7654321",
        }
        res = self.run_engine(work, wf, args, env)
        self.assertEqual(res.returncode, 0, res.stdout[-4000:] + "\n" + res.stderr[-4000:])
        star = support.load_records(tmp / "stub_state", "STAR")
        self.assertEqual(len(star), 3)
        # limit_align max=2 and one unit per align rule permits two STARs at once.
        self.assertEqual(support.max_overlap(star), 2)

    def test_main_srr_separator_shell_metachar_executed(self):
        header = ["Dataset", "GSE", "GSM", "gene", "method", "celline", "group",
                  "group_name", "type", "platform", "SRR", "paired"]
        paired_srrs = ["SRR9200001", "SRR9200002"]
        single_srrs = ["SRR9200003", "SRR9200004"]
        all_srrs = paired_srrs + single_srrs
        for sep_label, separator in (("semicolon", ";"), ("pipe", "|")):
            with self.subTest(separator=separator):
                tmp = self.tmp / f"sep-{sep_label}"
                tmp.mkdir()
                meta_text = "\t".join(header) + "\n" + "\n".join([
                    "\t".join(["D", "GSE1", "S1", "G", "ko", "C", "treat", "n",
                               "SRA", "P", separator.join(paired_srrs), "PAIRED"]),
                    "\t".join(["D", "GSE1", "S2", "G", "ko", "C", "control", "n",
                               "SRA", "P", separator.join(single_srrs), "SINGLE"]),
                ]) + "\n"
                staged = tmp / "staged_sra"
                for srr in all_srrs:
                    path = staged / srr / f"{srr}.sra"
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.write_text(f"SRA:{srr}\n")
                index = tmp / "star_index"
                index.mkdir()
                gtf = tmp / "genes.gtf"
                gtf.write_text("")
                extra = {
                    "STUB_PAIRED_SRRS": ",".join(paired_srrs),
                    "STUB_FASTERQ_SLEEP": "0.01",
                    "STUB_FASTP_SLEEP": "0.01",
                    "STUB_STAR_SLEEP": "0.01",
                    "STUB_SAMTOOLS_SLEEP": "0.01",
                    "STUB_BAMTOBW_SLEEP": "0.01",
                    "STUB_RSCRIPT_SLEEP": "0.01",
                }
                env = support.make_env(tmp, extra=extra)
                work, wf, meta = support.prepare_engine_workdir(
                    tmp, "main.oxoflow", {"cohort": ["S1"], "single": ["S2"]},
                    "SEP.txt", meta_text, envvars=engine_envvars(env),
                )
                wf_path = work / wf
                wf_text = wf_path.read_text(encoding="utf-8")
                self.assertEqual(wf_text.count('srr_separator = ","'), 1)
                wf_text = wf_text.replace(
                    'srr_separator = ","', f'srr_separator = "{separator}"', 1,
                )
                wf_path.write_text(wf_text, encoding="utf-8")
                args = {
                    "metadata": str(meta),
                    "db_id": "SEP",
                    "sra_data_path": str(staged),
                    "index": str(index),
                    "GTF": str(gtf),
                    "effective_genome_size": "7654321",
                }
                res = self.run_engine(work, wf, args, env)
                self.assertEqual(res.returncode, 0, res.stdout[-4000:] + "\n" + res.stderr[-4000:])
                counts = work / "03_merged_counts" / "SEP.tsv"
                self.assertTrue(counts.is_file())
                header_row, rows = parse_tsv(counts)
                self.assertEqual(set(header_row[1:]), {"S1", "S2"})
                values = {
                    row[0]: dict(zip(header_row[1:], map(int, row[1:])))
                    for row in rows
                }
                for sample in ("S1", "S2"):
                    self.assertEqual(values["ENSG000001"][sample], 10)
                    self.assertEqual(values["ENSG000002"][sample], 20)
                    self.assertEqual(values["ENSG000003"][sample], 30)
                fq = support.load_records(tmp / "stub_state", "fasterq-dump")
                self.assertEqual(sorted(rec["srr"] for rec in fq), all_srrs)

    def setup_encode(self):
        tmp = self.tmp / "encode"
        tmp.mkdir()
        text, accessions = encode_metadata()
        pw = tmp / "smtp.pw"
        pw.write_text(SECRET_FILE + "\n")
        os.chmod(pw, 0o600)
        extra = {
            "OXO_TEST_SMTP_MODE": "timeout",
            "STUB_FASTP_SLEEP": "0.05",
            "STUB_STAR_SLEEP": "0.05",
            "STUB_SAMTOOLS_SLEEP": "0.02",
            "STUB_BAMTOBW_SLEEP": "1.5",
            "STUB_RSCRIPT_SLEEP": "0.02",
        }
        env = support.make_env(tmp, fake_smtp=True, extra=extra)
        work, wf, meta = support.prepare_engine_workdir(
            tmp, "main_encode.oxoflow", {"paired": ["ENCsample001"], "single": ["ENCsample003"]},
            "ENCTEST.txt", text, envvars=engine_envvars(env),
        )
        raw = work / "00_raw_data"
        raw.mkdir(exist_ok=True)
        for acc in accessions:
            with gzip.open(raw / f"{acc}.fastq.gz", "wb") as fh:
                fh.write(f"@RAW:{acc}\nACGTACGT\n+\nIIIIIIII\n".encode())
        index = tmp / "star_index"
        index.mkdir()
        gtf = tmp / "genes.gtf"
        gtf.write_text("")
        args = {
            "metadata": str(meta),
            "db_id": "ENCTEST",
            "index": str(index),
            "GTF": str(gtf),
            "effective_genome_size": "222333",
            "mail": "true",
            "sender": "sender@example.com",
            "mail_to": "to@example.com",
            "sender_password_file": str(pw),
        }
        return tmp, work, wf, args, env

    def test_encode_workflow_both_branches_cleanup_and_mail_failure(self):
        tmp, work, wf, args, env = self.setup_encode()
        res = self.run_engine(work, wf, args, env)
        self.assertEqual(res.returncode, 0, res.stdout[-4000:] + "\n" + res.stderr[-4000:])
        rds = work / "05_DGE_analysis" / "ENCTEST.Rds"
        self.assertTrue(rds.is_file() and rds.stat().st_size > 0)
        self.assertIn("RDS:scripts/DESeq2_diff_encode.R", rds.read_text())
        self.assertFalse((work / "02_read_align").exists())
        for sample in ("ENCsample001", "ENCsample003"):
            bw = work / "04_bigwig" / f"{sample}.bw"
            self.assertTrue(bw.is_file(), sample)
            self.assertIn("gs=222333", bw.read_text())
            self.assertTrue((work / "log" / f"{sample}_fastp.log").is_file())
            self.assertIn("stub fastp", (work / "log" / f"{sample}_fastp.log").read_text())
            self.assertTrue((work / "log" / f"{sample}_Log.final.out").is_file())
        header, rows = parse_tsv(work / "03_merged_counts" / "ENCTEST.tsv")
        self.assertEqual(header[0], "0")
        self.assertEqual(set(header[1:]), {"ENCsample001", "ENCsample003"})
        values = {r[0]: dict(zip(header[1:], map(int, r[1:]))) for r in rows}
        self.assertEqual(values["ENSG000001"], {"ENCsample001": 10, "ENCsample003": 10})
        for acc in ("ENCFF000001", "ENCFF000002", "ENCFF000005"):
            self.assertTrue((work / "00_raw_data" / f"{acc}.fastq.gz").is_file())
        for name in ("ENCsample001_R1.fq", "ENCsample001_R2.fq", "ENCsample003.fq"):
            self.assertTrue((work / "01_clean_data" / name).is_file(), name)
        bench_dir = work / "benchmark" / "STAR"
        self.assertTrue(bench_dir.is_dir())
        self.assertEqual(list(bench_dir.iterdir()), [])
        ckpt = json.loads((work / ".oxo-flow" / "checkpoint.json").read_text())
        align_bench = [
            v for k, v in ckpt.get("benchmarks", {}).items()
            if k.startswith("align_and_count")
        ]
        self.assertEqual(len(align_bench), 2, ckpt.get("benchmarks"))
        state = tmp / "stub_state"
        fastp = support.load_records(state, "fastp")
        self.assertEqual(len(fastp), 2)
        self.assertEqual({r["sample"] for r in fastp}, {"ENCsample001", "ENCsample003"})
        star = support.load_records(state, "STAR")
        self.assertEqual({r["sample"] for r in star}, {"ENCsample001", "ENCsample003"})
        bw = support.load_records(state, "bamCoverage")
        self.assertEqual(len(bw), 2)
        self.assertTrue(all(r.get("bam_after") and r.get("bai_after") for r in bw), bw)
        smtp = [json.loads(line) for line in (tmp / "smtp-records.jsonl").read_text().splitlines()]
        login = [r for r in smtp if r["event"] == "login"]
        self.assertEqual(len(login), 1)
        self.assertEqual(login[0]["password"], SECRET_FILE)
        for rec in smtp:
            self.assertNotIn(SECRET_FILE, " ".join(rec.get("argv", [])))
        check_tree_no_secret(work, SECRET_FILE)
        self.assertNotIn(SECRET_FILE, res.stdout + res.stderr)
        # Rerun with --rerun: stable and clean.
        first = rds.read_bytes()
        res = self.run_engine(work, wf, args, env)
        self.assertEqual(res.returncode, 0, res.stdout[-4000:] + "\n" + res.stderr[-4000:])
        self.assertEqual(rds.read_bytes(), first)
        self.assertFalse((work / "02_read_align").exists())
        self.assertEqual(len(support.load_records(state, "fastp")), 4)


if __name__ == "__main__":
    unittest.main()
