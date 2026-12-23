"""Contract guards tying README/docs claims to shipped workflows and engine 0.38.0.

The guards are intentionally behavioral where possible: they execute minimal
engine probes for CLI ordering, workdir/checkpoint semantics, and documented
output persistence, and fail if README claims drift away from observed
behavior. Mutation self-tests ensure the static detectors actually catch the
historical wrong wording.
"""

import importlib.util
import json
import os
import re
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))
import support

README = support.ROOT / "README.md"
OVERRIDE_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*=")
RUN_CMD_RE = re.compile(r"oxo-flow\s+run\b([^\n`]*)")


def flags_after_override(text):
    """Return (command, flag) pairs with a command flag after a KEY=VALUE."""
    bad = []
    for match in RUN_CMD_RE.finditer(text):
        args = match.group(1).split("#", 1)[0]
        seen_override = False
        for token in args.split():
            token = token.strip("`.,;:()[]")
            if OVERRIDE_RE.match(token):
                seen_override = True
            elif seen_override and token.startswith("-") and token not in ("-", "--"):
                bad.append((match.group(0).strip(), token))
    return bad


def table_column_mismatches(lines):
    """Return line numbers whose Markdown table cell count differs from header."""
    mismatches = []
    in_table = False
    expected = None
    for lineno, line in enumerate(lines, 1):
        stripped = line.strip()
        if stripped.startswith("|") and stripped.endswith("|"):
            cells = re.split(r"(?<!\\)\|", stripped)
            count = len(cells) - 2  # leading/trailing empty split parts
            if not in_table:
                in_table = True
                expected = count
            if count != expected:
                mismatches.append((lineno, count, expected))
        else:
            in_table = False
            expected = None
    return mismatches


class ReadmeStaticContractTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.readme = README.read_text(encoding="utf-8")
        cls.lines = cls.readme.splitlines()

    def test_run_examples_put_flags_before_overrides(self):
        self.assertEqual(flags_after_override(self.readme), [])
        self.assertIn(
            "oxo-flow run main.oxoflow -j 8 metadata=metadata/my_cohort.txt",
            self.readme,
        )
        # Mutation self-tests: the historical bad examples must be detected.
        self.assertTrue(flags_after_override(
            "`oxo-flow run main.oxoflow metadata=m.txt GTF=g.gtf -j 8`"
        ))
        self.assertTrue(flags_after_override(
            "drives `oxo-flow run … metadata=… db_id=… -j N -r 3`"
        ))
        self.assertFalse(flags_after_override(
            "`oxo-flow run main.oxoflow -j 8 metadata=m.txt db_id=m`"
        ))

    def test_markdown_tables_have_consistent_columns(self):
        self.assertEqual(table_column_mismatches(self.lines), [])
        onsuccess = next(
            line for line in self.lines if line.startswith("| onsuccess |")
        )
        self.assertIn(r"\|\| true", onsuccess)
        # Mutation self-test: the pre-fix unescaped pipes must be flagged.
        old_table = [
            "| a | b | c | d |",
            "|---|---|---|---|",
            "| onsuccess | wf | sh | notes with `|| true` masking |",
        ]
        self.assertTrue(table_column_mismatches(old_table))
        escaped = [
            "| a | b | c | d |",
            "|---|---|---|---|",
            r"| onsuccess | wf | sh | notes with `\|\| true` masking |",
        ]
        self.assertEqual(table_column_mismatches(escaped), [])

    def test_output_cleanup_docs_match_engine_behavior(self):
        self.assertNotIn("do not survive a fully successful run", self.readme)
        raw = next(l for l in self.lines if l.startswith("00_raw_data/"))
        clean = next(l for l in self.lines if l.startswith("01_clean_data/"))
        self.assertIn("persists after success", raw)
        self.assertNotIn("temporary", raw.lower())
        self.assertIn("persists after success", clean)
        self.assertNotIn("temporary", clean.lower())
        self.assertIn("only `02_read_align/` is removed automatically", self.readme)
        self.assertIn("persist after a successful run", self.readme)

        def docs_accurate(lines):
            raw_line = next((l for l in lines if l.startswith("00_raw_data/")), "")
            clean_line = next((l for l in lines if l.startswith("01_clean_data/")), "")
            return (
                "persists after success" in raw_line
                and "temporary" not in raw_line.lower()
                and "persists after success" in clean_line
                and "temporary" not in clean_line.lower()
                and any("02_read_align" in l and "removed" in l for l in lines)
            )

        self.assertTrue(docs_accurate(self.lines))
        self.assertFalse(docs_accurate([
            "00_raw_data/ merged raw FASTQ (temporary; consumed by fastp)",
            "01_clean_data/ fastp-trimmed FASTQ (temporary; consumed by STAR)",
            "02_read_align/ removed automatically after DGE",
        ]))

    def test_benchmark_docs_match_engine_behavior(self):
        self.assertNotIn("STAR benchmark timing", self.readme)
        self.assertIn("does not materialize", self.readme)
        self.assertIn("checkpoint", self.readme)
        self.assertIn("benchmarks", self.readme)
        bench_line = next(
            l for l in self.lines if l.startswith("benchmark/STAR/")
        )
        self.assertIn("empty with oxo-flow 0.38.0", bench_line)
        self.assertIn("checkpoint", bench_line)

        def docs_accurate(lines):
            joined = "\n".join(lines)
            return (
                "does not materialize" in joined
                and "benchmarks" in joined
                and not any(
                    l.startswith("benchmark/STAR/{sample}.tsv") for l in lines
                )
            )

        self.assertTrue(docs_accurate(self.lines))
        self.assertFalse(docs_accurate([
            "benchmark/STAR/{sample}.tsv       STAR benchmark timing",
        ]))

    def test_no_invented_index_builder_claim(self):
        self.assertNotIn("STAR index builder scales", self.readme)
        self.assertNotIn("`genomeGenerate` fails", self.readme)
        self.assertIn("does not run `genomeGenerate`", self.readme)
        self.assertIn("pre-built", self.readme)
        for name in ("main.oxoflow", "main_encode.oxoflow"):
            wf = support.load_toml(name)
            self.assertNotIn("reference_dir", wf, name)
            self.assertNotIn("references", wf, name)
            wf_text = (support.ROOT / name).read_text(encoding="utf-8")
            self.assertNotIn("genomeGenerate", wf_text, name)
            self.assertNotIn("genomeSAindexNbases", wf_text, name)

        def invents_builder(joined):
            return (
                "STAR index builder scales" in joined
                or "`genomeGenerate` fails" in joined
            )

        self.assertTrue(invents_builder(
            "the STAR index builder scales `--genomeSAindexNbases` automatically"
        ))
        self.assertTrue(invents_builder(
            "STAR/fastp fails to find the index/GTF or `genomeGenerate` fails"
        ))
        self.assertFalse(invents_builder(self.readme))

    def test_workdir_docs_semantics(self):
        self.assertNotIn("for the checkpoint directory", self.readme)
        self.assertIn("workflow file's directory", self.readme)
        self.assertIn("changes the rule execution working directory and", self.readme)
        self.assertIn("the output root", self.readme)
        self.assertIn("relative config paths", self.readme)
        self.assertIn("resolve against `DIR`", self.readme)
        self.assertIn("`--checkpoint PATH`", self.readme)
        self.assertIn("only the checkpoint path", self.readme)

        def old_semantics(joined):
            return "for the checkpoint directory" in joined

        self.assertTrue(old_semantics(
            "pass absolute paths (... and `--workdir` / `-d` for the checkpoint directory)"
        ))
        self.assertFalse(old_semantics(self.readme))

    def test_error_and_fixture_wording_accurate(self):
        self.assertNotIn("manifest", self.readme)
        self.assertNotIn("active sample", self.readme)
        self.assertIn("not found in metadata", self.readme)
        for script in ("merge_reads.py", "dump_sra.py"):
            script_text = (support.ROOT / "scripts" / script).read_text(encoding="utf-8")
            self.assertIn("sample {sample} not found in metadata", script_text, script)
        self.assertNotIn("fixtures are yeast", self.readme)
        self.assertIn("human MCF7", self.readme)
        self.assertIn("ARID1A", self.readme)
        for fixture in ("D21122_6sample.txt", "ENCODE_example.txt"):
            content = (
                support.ROOT / "test" / "fixtures" / "metadata" / fixture
            ).read_text(encoding="utf-8")
            self.assertIn("MCF7", content, fixture)
            self.assertTrue("ARID1A" in content or "TP53" in content, fixture)

    def test_metadata_table_documents_batch_required_columns(self):
        """scripts/run_batch.py validate_metadata_file rejects a metadata file
        missing any of its required columns before any run starts, so the
        README metadata table must document every required column (the
        historical table omitted `GSE`, which is batch-mode required)."""
        batch = (support.ROOT / "scripts" / "run_batch.py").read_text(encoding="utf-8")
        match = re.search(r"required_columns\s*=\s*\[([^\]]*)\]", batch)
        self.assertIsNotNone(match, "run_batch.py required_columns list not found")
        required = re.findall(r"'([^']+)'", match.group(1))
        self.assertTrue(required, "empty required_columns list in run_batch.py")
        for col in required:
            self.assertIn(
                f"| `{col}` |", self.readme,
                f"README metadata table omits column {col} required by run_batch.py",
            )

        def omits_gse_row(readme_text):
            return "| `GSE` |" not in readme_text

        self.assertTrue(omits_gse_row(
            "| `GSM` | sample fan-out |\n| `SRR` | get_sra |\n"
            "| `paired` | routing |\n| `group` | DESeq2 design |\n"
        ), "detector must flag a table without the GSE row")
        self.assertFalse(omits_gse_row(self.readme))

    def test_metadata_engine_contract_matches_upstream_port(self):
        """metadata.json engine contract (workflow-repo-spec schema table):
        a port declares the UPSTREAM workflow engine (snakemake|nextflow);
        "oxo-flow" is reserved for originals. The oxo-flow runtime floor
        stays declared in installation.engine."""
        meta = json.loads(
            (support.ROOT / "metadata.json").read_text(encoding="utf-8"))

        def engine_contract_errors(m):
            errors = []
            if m.get("origin") == "port" and m.get("engine") not in ("snakemake", "nextflow"):
                errors.append(
                    "origin=port must declare the upstream workflow engine "
                    "(snakemake|nextflow) in engine, got %r; the oxo-flow "
                    "runtime floor belongs in installation.engine"
                    % (m.get("engine"),))
            if "oxo-flow" not in m.get("installation", {}).get("engine", ""):
                errors.append(
                    "installation.engine must keep declaring the oxo-flow "
                    "runtime requirement")
            return errors

        self.assertEqual(engine_contract_errors(meta), [])
        self.assertEqual(meta.get("engine"), "snakemake",
                         "upstream xuzhougeng/auto_sra_rnaseq_pipeline is a "
                         "Snakemake workflow (Snakefile, rules/*.smk)")
        # Mutation self-checks: the historical wrong value (a port claiming
        # engine=oxo-flow) and a dropped oxo-flow runtime floor must both be
        # flagged by the contract detector.
        for mutate, label in (
            (lambda m: m.__setitem__("engine", "oxo-flow"), "engine=oxo-flow"),
            (lambda m: m["installation"].pop("engine"), "missing installation.engine"),
            (lambda m: m.__setitem__("engine", None), "engine=null"),
        ):
            bad = json.loads(json.dumps(meta))
            mutate(bad)
            self.assertTrue(engine_contract_errors(bad),
                            "engine contract did not catch mutation: %s" % label)

    def test_password_file_wording_is_precise_about_argv(self):
        """The rule shells pass --password-file "{config.sender_password_file}":
        only the password contents are absent from config/argv, while the
        0600 file's path is on the command line. The historical wording
        claimed the file itself is never passed on the command line."""
        self.assertNotIn("never passed on the command line", self.readme)
        self.assertIn("--password-file", self.readme)
        self.assertIn("contents are never in config or on a command line", self.readme)
        for wf in ("main.oxoflow", "main_encode.oxoflow"):
            wf_text = (support.ROOT / wf).read_text(encoding="utf-8")
            self.assertIn(
                '--password-file "{config.sender_password_file}"', wf_text, wf,
            )

        def claims_file_never_on_argv(joined):
            return "never passed on the command line" in joined

        self.assertTrue(claims_file_never_on_argv(
            "`sender_password_file` is a host-side `0600` file "
            "(never passed on the command line)"
        ), "detector must flag the historical wording")
        self.assertFalse(claims_file_never_on_argv(self.readme))

    def test_env_specs_have_no_internal_diagnostics(self):
        def internal_jargon(text):
            lowered = text.lower()
            return any(token in lowered for token in ("live:", "campaign", "clindet"))

        for env_file in sorted((support.ROOT / "envs").glob("*.yaml")):
            text = env_file.read_text(encoding="utf-8")
            self.assertFalse(internal_jargon(text), env_file.name)
        align = (support.ROOT / "envs" / "align.yaml").read_text(encoding="utf-8")
        self.assertIn("2.7.11b", align)
        self.assertIn("2.7.1a", align)
        self.assertIn("samtools =1.22", align)
        self.assertTrue(internal_jargon(
            "# hosts (live: 20h spin at the thread-creation phase, zero progress)"
        ))
        self.assertTrue(internal_jargon("# the combo live-verified in the clindet campaign"))


class ReadmeContractEngineTests(unittest.TestCase):
    def setUp(self):
        self.oxo = support.engine_path()
        if not self.oxo:
            self.skipTest("oxo-flow engine not available (set OXO=/path/to/oxo-flow)")
        self.tmp = Path(tempfile.mkdtemp(prefix="docs-contract-"))
        self.env = support.make_env(self.tmp)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_documented_flags_first_overrides_execute(self):
        wf = self.tmp / "probe.oxoflow"
        wf.write_text(
            '[workflow]\nname = "probe"\n\n[config]\n'
            'metadata = "orig.txt"\ndb_id = "x"\nsra_data_path = "sra"\n'
            'index = "idx"\nGTF = "g.gtf"\n\n[[rules]]\nname = "a"\n'
            'output = ["out.txt"]\n'
            "shell = \"echo '{config.metadata}|{config.db_id}|"
            "{config.sra_data_path}|{config.index}|{config.GTF}' > out.txt\"\n",
            encoding="utf-8",
        )
        res = support.run_cmd([
            self.oxo, "run", str(wf), "-j", "1", "--skip-env-setup",
            "metadata=m.txt", "db_id=my", "sra_data_path=/data/sra",
            "index=/data/STAR", "GTF=/data/g.gtf",
        ], cwd=self.tmp, env=self.env)
        self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
        self.assertEqual(
            (self.tmp / "out.txt").read_text(encoding="utf-8").strip(),
            "m.txt|my|/data/sra|/data/STAR|/data/g.gtf",
        )

    def test_documented_dry_run_override_plan_succeeds(self):
        idx = self.tmp / "idx"
        idx.mkdir()
        sra = self.tmp / "sra"
        sra.mkdir()
        gtf = self.tmp / "genes.gtf"
        gtf.write_text("", encoding="utf-8")
        meta = support.ROOT / "test" / "fixtures" / "metadata" / "D21122_6sample.txt"
        res = support.run_cmd([
            self.oxo, "dry-run", str(support.ROOT / "main.oxoflow"),
            "-d", str(self.tmp),
            f"metadata={meta}", "db_id=D21122_6sample",
            f"sra_data_path={sra}", f"index={idx}", f"GTF={gtf}",
        ], cwd=self.tmp, env=self.env)
        self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
        # The dry-run suggestion derives --jobs width from the DAG and the
        # runtime CPU count (8 on the macOS review host, 4 on GitHub's
        # ubuntu-latest runner), so assert the stable flags-first shape with
        # any positive integer width.
        suggested = re.search(
            r"To execute:\s+oxo-flow run "
            + re.escape(str(support.ROOT / "main.oxoflow"))
            + r" -d "
            + re.escape(str(self.tmp))
            + r" -j (\d+) metadata=",
            res.stdout + res.stderr,
        )
        self.assertIsNotNone(suggested, res.stdout[-2000:] + res.stderr[-2000:])
        self.assertGreater(int(suggested.group(1)), 0)
        # Mutation self-test: the historical literal -j 8 assertion would
        # reject a 4-core CI suggestion, while this contract accepts it.
        four_core = (
            f"To execute:  oxo-flow run {support.ROOT / 'main.oxoflow'} "
            f"-d {self.tmp} -j 4 metadata=test/fixtures/metadata/D21122_6sample.txt"
        )
        self.assertRegex(
            four_core,
            r"To execute:\s+oxo-flow run "
            + re.escape(str(support.ROOT / "main.oxoflow"))
            + r" -d "
            + re.escape(str(self.tmp))
            + r" -j \d+ metadata=",
        )
        self.assertNotIn(
            f"oxo-flow run {support.ROOT / 'main.oxoflow'} -d {self.tmp} -j 8 metadata=",
            four_core,
        )

    def test_workdir_default_dash_d_and_checkpoint_semantics(self):
        wfdir = self.tmp / "wfdir"
        (wfdir / "scripts").mkdir(parents=True)
        elsewhere = self.tmp / "elsewhere"
        elsewhere.mkdir()
        script = wfdir / "scripts" / "run.sh"
        script.write_text(
            "#!/usr/bin/env bash\nprintf 'script-ok\\n' > script.txt\n",
            encoding="utf-8",
        )
        os.chmod(script, 0o755)
        wf = wfdir / "probe.oxoflow"
        wf.write_text(
            '[workflow]\nname = "probe"\n\n[[rules]]\nname = "a"\n'
            'output = ["out.txt"]\nshell = "pwd > out.txt"\n\n'
            '[[rules]]\nname = "b"\noutput = ["script.txt"]\n'
            'script = "scripts/run.sh"\ndepends_on = ["a"]\n',
            encoding="utf-8",
        )
        base = [self.oxo, "run", str(wf), "--skip-env-setup", "--no-report-snapshot"]

        # Default workdir is the workflow file's directory, not the caller cwd.
        res = support.run_cmd(base, cwd=elsewhere, env=self.env)
        self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
        self.assertEqual(
            (wfdir / "out.txt").read_text(encoding="utf-8").strip(),
            os.path.realpath(wfdir),
        )
        self.assertEqual((wfdir / "script.txt").read_text(encoding="utf-8"), "script-ok\n")
        self.assertTrue((wfdir / ".oxo-flow" / "checkpoint.json").is_file())
        self.assertEqual(list(elsewhere.iterdir()), [])

        # -d moves rule cwd, relative outputs, and the default checkpoint.
        outdir = self.tmp / "outdir"
        res = support.run_cmd(base[:4] + ["-d", str(outdir)] + base[4:] + ["--rerun"],
                              cwd=elsewhere, env=self.env)
        self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
        self.assertEqual(
            (outdir / "out.txt").read_text(encoding="utf-8").strip(),
            os.path.realpath(outdir),
        )
        self.assertEqual((outdir / "script.txt").read_text(encoding="utf-8"), "script-ok\n")
        self.assertTrue((outdir / ".oxo-flow" / "checkpoint.json").is_file())

        # --checkpoint changes only the checkpoint path; outputs stay in workdir.
        ckpt = self.tmp / "custom" / "checkpoint.json"
        ckpt.parent.mkdir()
        res = support.run_cmd(base + ["--checkpoint", str(ckpt), "--rerun"],
                              cwd=elsewhere, env=self.env)
        self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
        self.assertTrue(ckpt.is_file())
        self.assertTrue((wfdir / "out.txt").is_file())
        json.loads(ckpt.read_text(encoding="utf-8"))

    def test_relative_config_paths_follow_default_and_dash_d_workdirs(self):
        wfdir = self.tmp / "wfcfg"
        wfdir.mkdir()
        (wfdir / "data.txt").write_text("WF\n", encoding="utf-8")
        outdir = self.tmp / "outcfg"
        outdir.mkdir()
        (outdir / "data.txt").write_text("OUT\n", encoding="utf-8")
        wf = wfdir / "probe.oxoflow"
        wf.write_text(
            '[workflow]\nname = "probe"\n\n[config]\nmetadata = "data.txt"\n\n'
            '[[rules]]\nname = "a"\noutput = ["got.txt"]\n'
            'shell = "cat \\"{config.metadata}\\" > got.txt"\n',
            encoding="utf-8",
        )
        base = [self.oxo, "run", str(wf), "--skip-env-setup", "--no-report-snapshot"]

        # Default workdir: relative config paths resolve against the workflow dir.
        res = support.run_cmd(base, cwd=self.tmp, env=self.env)
        self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
        self.assertEqual((wfdir / "got.txt").read_text(encoding="utf-8"), "WF\n")
        self.assertFalse((self.tmp / "got.txt").exists())

        # -d DIR: relative config paths and outputs follow the execution cwd DIR.
        res = support.run_cmd(base[:4] + ["-d", str(outdir)] + base[4:] + ["--rerun"],
                              cwd=self.tmp, env=self.env)
        self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
        self.assertEqual((outdir / "got.txt").read_text(encoding="utf-8"), "OUT\n")


class BatchRunnerEngineTests(unittest.TestCase):
    def setUp(self):
        self.oxo = support.engine_path()
        if not self.oxo:
            self.skipTest("oxo-flow engine not available (set OXO=/path/to/oxo-flow)")
        self.tmp = Path(tempfile.mkdtemp(prefix="batch-order-"))
        scripts_dir = str(support.ROOT / "scripts")
        if scripts_dir not in sys.path:
            sys.path.insert(0, scripts_dir)
        spec = importlib.util.spec_from_file_location(
            "run_batch", support.ROOT / "scripts" / "run_batch.py"
        )
        self.mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.mod)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_run_oxoflow_executes_with_flags_before_overrides(self):
        work = self.tmp / "work"
        work.mkdir()
        (work / "wf.oxoflow").write_text(
            '[workflow]\nname = "batchprobe"\n\n[config]\n'
            'metadata = "unused.txt"\ndb_id = "unused"\n\n[[rules]]\n'
            'name = "a"\noutput = ["batch.txt"]\n'
            "shell = \"echo '{config.metadata}|{config.db_id}' > batch.txt\"\n",
            encoding="utf-8",
        )
        env = {
            "HOME": str(self.tmp / "home"),
            "TMPDIR": str(self.tmp / "tmp"),
            "PATH": os.environ.get("PATH", ""),
        }
        (self.tmp / "home").mkdir()
        (self.tmp / "tmp").mkdir()
        with mock.patch.dict(os.environ, env, clear=True):
            ok, err = self.mod.run_oxoflow(
                self.oxo, "wf.oxoflow", "meta.txt", "meta", 1,
                timeout=30, root_dir=str(work),
            )
        self.assertTrue(ok, err)
        self.assertEqual(
            (work / "batch.txt").read_text(encoding="utf-8").strip(),
            "meta.txt|meta",
        )


if __name__ == "__main__":
    unittest.main()
