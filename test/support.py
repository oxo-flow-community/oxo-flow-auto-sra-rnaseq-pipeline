"""Shared helpers for the executed runtime test suite."""

import json
import os
import re
import shutil
import subprocess
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
STUBS = ROOT / "test" / "stubs"
STUB_TOOL = STUBS / "stub_tool.py"
TOOL_NAMES = ["fasterq-dump", "fastp", "STAR", "samtools", "bamCoverage", "Rscript"]


def make_stub_bin(tmp_path: Path) -> Path:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(parents=True, exist_ok=True)
    for tool in TOOL_NAMES:
        link = bin_dir / tool
        if link.exists() or link.is_symlink():
            link.unlink()
        link.symlink_to(STUB_TOOL)
    for name in ("python", "python3"):
        link = bin_dir / name
        if link.exists() or link.is_symlink():
            link.unlink()
        link.symlink_to(sys.executable)
    return bin_dir


def make_env(tmp_path: Path, fake_smtp: bool = False, extra: dict | None = None) -> dict:
    bin_dir = make_stub_bin(tmp_path)
    state = tmp_path / "stub_state"
    state.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["PATH"] = os.pathsep.join([str(bin_dir), env.get("PATH", "")])
    env["STUB_STATE_DIR"] = str(state)
    if fake_smtp:
        existing = env.get("PYTHONPATH", "")
        env["PYTHONPATH"] = str(STUBS) + (os.pathsep + existing if existing else "")
        env["OXO_TEST_FAKE_SMTP"] = "1"
        env["OXO_TEST_SMTP_RECORD"] = str(tmp_path / "smtp-records.jsonl")
        env.setdefault("OXO_TEST_SMTP_MODE", "success")
    if extra:
        env.update({k: str(v) for k, v in extra.items()})
    return env


def run_cmd(cmd, cwd=None, env=None, timeout=120, input_text=None):
    return subprocess.run(
        [str(x) for x in cmd],
        cwd=str(cwd) if cwd is not None else None,
        env=env,
        timeout=timeout,
        capture_output=True,
        text=True,
        input=input_text,
    )


def load_records(state_dir: Path, tool: str | None = None) -> list:
    state_dir = Path(state_dir)
    if not state_dir.exists():
        return []
    records = []
    for path in sorted(state_dir.glob("*.json")):
        if path.name.endswith(".lock"):
            continue
        try:
            rec = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if tool is None or rec.get("tool") == tool:
            records.append(rec)
    records.sort(key=lambda r: (r.get("start", 0), r.get("pid", 0), r.get("argv", [])))
    return records


def max_overlap(records) -> int:
    events = []
    for rec in records:
        if "start" not in rec or "end" not in rec:
            continue
        events.append((rec["start"], 1))
        events.append((rec["end"], -1))
    events.sort(key=lambda item: (item[0], item[1]))
    current = peak = 0
    for _, delta in events:
        current += delta
        peak = max(peak, current)
    return peak


def write_tsv(path: Path, header: list, rows: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(str(v) for v in row) + "\n")


def load_toml(name: str) -> dict:
    with open(ROOT / name, "rb") as fh:
        return tomllib.load(fh)


def render_text(text: str, mapping: dict) -> str:
    def repl(match):
        key = match.group(1)
        if key in mapping:
            value = mapping[key]
            if isinstance(value, bool):
                return "true" if value else "false"
            return str(value)
        return match.group(0)

    # Longest keys first so {input[0]} is not shadowed by {input}.
    keys = sorted(mapping, key=len, reverse=True)
    pattern = r"\{(" + "|".join(re.escape(k) for k in keys) + r")\}"
    return re.sub(pattern, repl, text)


def shell_for_rule(rule: dict, config: dict, sample: str, inputs: list, outputs: list,
                   threads: int = 1) -> str:
    mapping = {f"config.{k}": v for k, v in config.items()}
    mapping.update({f"params.{k}": v for k, v in rule.get("params", {}).items()})
    mapping["sample"] = sample
    mapping["threads"] = threads
    mapping["input"] = " ".join(inputs)
    mapping["output"] = " ".join(outputs)
    for i, value in enumerate(inputs):
        mapping[f"input[{i}]"] = value
    for i, value in enumerate(outputs):
        mapping[f"output[{i}]"] = value
    return render_text(rule["shell"], mapping)


def replace_group_samples(text: str, group: str, samples: list) -> str:
    pattern = re.compile(
        r'(\[\[sample_groups\]\]\s*\nname\s*=\s*"' + re.escape(group) +
        r'"\s*\nsamples\s*=\s*\[)(.*?)(\])',
        re.DOTALL,
    )
    body = "\n    " + ", ".join(f'"{s}"' for s in samples) + ",\n"
    new_text, count = pattern.subn(lambda m: m.group(1) + body + m.group(3), text, count=1)
    if count != 1:
        raise AssertionError(f"sample group {group!r} not found in workflow")
    return new_text


def strip_conda_envs(text: str) -> str:
    return re.sub(r"(?m)^environment\s*=\s*\{[^\n]*\}[^\n]*\n", "", text)


def inject_rule_envvars(text: str, envvars: dict | None) -> str:
    """Attach a test-only [rules.envvars] table to every rule block.

    oxo-flow strips arbitrary host environment variables from rule processes,
    so stub controls must be passed as declared rule envvars in the test
    workflow copy (the real workflow files never carry test envvars).
    """
    if not envvars:
        return text
    lines = ["[rules.envvars]"]
    for key in sorted(envvars):
        lines.append(f"{key} = {json.dumps(str(envvars[key]))}")
    table = "\n".join(lines) + "\n"
    parts = re.split(r"(?m)^(?=\[\[rules\]\])", text)
    return parts[0] + table.join(parts[1:]) + (table if len(parts) > 1 else "")


def engine_path():
    candidate = os.environ.get("OXO")
    if candidate:
        if os.path.exists(candidate):
            return candidate
        resolved = shutil.which(candidate)
        if resolved:
            return resolved
    return shutil.which("oxo-flow")


def prepare_engine_workdir(tmp_path: Path, source_name: str, groups: dict,
                           metadata_name: str, metadata_text: str,
                           envvars: dict | None = None):
    workdir = tmp_path / "work"
    workdir.mkdir(parents=True, exist_ok=True)
    shutil.copytree(ROOT / "scripts", workdir / "scripts")
    text = (ROOT / source_name).read_text(encoding="utf-8")
    text = strip_conda_envs(text)
    for group, samples in groups.items():
        text = replace_group_samples(text, group, samples)
    text = inject_rule_envvars(text, envvars)
    workflow_name = source_name
    (workdir / workflow_name).write_text(text, encoding="utf-8")
    meta_path = workdir / metadata_name
    meta_path.write_text(metadata_text, encoding="utf-8")
    return workdir, workflow_name, meta_path
