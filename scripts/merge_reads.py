#!/usr/bin/env python3
"""Port of the upstream merge_R1_data / merge_R2_data / merge_data rules and
their get_merged_input_data_R1/R2 input functions.

Concatenates the per-SRR FASTQ files of one sample in metadata order
(upstream shell: `cat {input} > {output}`).

--read 1/2 merges paired-end reads (sra/{srr}_1.fastq / _2.fastq into
00_raw_data/{sample}_R1.fq / _R2.fq); --read 0 merges single-end reads
(sra/{srr}.fastq into 00_raw_data/{sample}.fq), the upstream merge_data
rule.

Resume safety (live-audit fix): the merged output is written to a temporary
file in the output directory, fsynced, and atomically renamed into place
before any input is touched. Only after the rename are the consumed per-SRR
FASTQs deleted, and the per-sample dump marker is invalidated once no FASTQ
of the sample remains (or by the last paired-end sibling). If a later attempt
finds a dump marker with missing inputs (an interrupted cleanup or a stale
marker), it regenerates the sample's FASTQs via dump_sra.py under a marker
lock instead of polling 90 minutes for files a previous attempt deleted.
"""

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
import time

try:
    import fcntl
except ImportError:  # pragma: no cover - non-POSIX fallback
    fcntl = None

import pandas as pd

from _common import remove_path, validate_id


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--metadata", required=True)
    p.add_argument("--separator", default=",")
    p.add_argument("--sample", required=True)
    p.add_argument("--read", required=True, choices=["0", "1", "2"],
                   help="0 = single-end merge (upstream merge_data), 1/2 = paired-end (upstream merge_R1/R2_data)")
    p.add_argument("--output", required=True)
    p.add_argument("--wait-seconds", type=float, default=5400.0,
                   help="maximum time to wait for dump FASTQs that are still being produced (default 5400)")
    p.add_argument("--poll-seconds", type=float, default=30.0,
                   help="poll interval while waiting for dump FASTQs (default 30)")
    return p.parse_args()


def marker_path(sample: str) -> str:
    return os.path.join("sra", sample + ".dumped")


def resolve_inputs(df, args, sample: str):
    rows = df.loc[df["GSM"] == sample]
    if rows.empty:
        raise ValueError(f"sample {sample} not found in metadata")

    paired = str(rows["paired"].tolist()[0]).strip().upper()
    if paired not in ("PAIRED", "SINGLE"):
        raise ValueError(
            f"sample {sample} has paired='{paired}' in the metadata; expected PAIRED or SINGLE"
        )
    is_single = args.read == "0"
    if is_single and paired == "PAIRED":
        raise ValueError(
            f"sample {sample} is PAIRED in the metadata but this is the single-end merge "
            "(--read 0); move it to the 'single' sample group"
        )
    if not is_single and paired == "SINGLE":
        raise ValueError(
            f"sample {sample} is SINGLE in the metadata but this is the paired-end merge "
            f"(--read {args.read}); move it to the 'cohort' sample group"
        )

    srr_ids = []
    for item in str(rows["SRR"].tolist()[0]).split(args.separator):
        item = item.strip()
        if item:
            srr_ids.append(validate_id(item, "SRR"))
    srr_ids = list(dict.fromkeys(srr_ids))
    if not srr_ids:
        raise ValueError(f"no SRR accessions found for sample {sample}")

    if is_single:
        inputs = [f"sra/{srr}.fastq" for srr in srr_ids]
    else:
        inputs = [f"sra/{srr}_{args.read}.fastq" for srr in srr_ids]
    return inputs, srr_ids


def _redump_sample(sample: str, metadata: str, separator: str) -> None:
    """Regenerate a sample's per-SRR FASTQs after a stale dump marker.

    Called only when a completion marker exists while its FASTQs are missing
    (e.g. an interrupted merge deleted inputs before the marker was
    invalidated). The merge rule is capped by limit_merge=2, so recovery
    dumps cannot exceed the global limit_dump=2 budget.
    """
    dump_script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dump_sra.py")
    cmd = [
        sys.executable,
        dump_script,
        "--metadata", metadata,
        "--separator", separator,
        "--sample", sample,
    ]
    print(
        f"dump marker {marker_path(sample)} exists but FASTQ file(s) are missing; "
        "regenerating them via dump_sra.py",
        file=sys.stderr,
    )
    completed = subprocess.run(cmd, check=False)
    if completed.returncode != 0:
        raise RuntimeError(
            f"dump_sra.py recovery failed for sample {sample} with exit code {completed.returncode}"
        )


def wait_for_inputs(inputs, sample: str, metadata: str, separator: str,
                    wait_seconds: float, poll_seconds: float) -> None:
    missing = [path for path in inputs if not os.path.isfile(path)]
    if not missing:
        return

    marker = marker_path(sample)
    if os.path.lexists(marker):
        # A completion marker with missing inputs means a previous attempt
        # consumed/deleted the FASTQs before invalidating the marker (or a
        # stale marker from an interrupted run). Serialize recovery on the
        # marker file, then regenerate the sample's FASTQs.
        if fcntl is not None:
            try:
                lock_fd = open(marker, "r", encoding="utf-8")
            except FileNotFoundError:
                lock_fd = None
            if lock_fd is not None:
                try:
                    fcntl.flock(lock_fd.fileno(), fcntl.LOCK_EX)
                    if any(not os.path.isfile(path) for path in inputs):
                        if os.path.lexists(marker):
                            remove_path(marker)
                        _redump_sample(sample, metadata, separator)
                finally:
                    lock_fd.close()
        else:
            remove_path(marker)
            _redump_sample(sample, metadata, separator)
        if all(os.path.isfile(path) for path in inputs):
            return

    print(f"waiting for FASTQ file(s): {', '.join(missing)}", file=sys.stderr)
    deadline = time.monotonic() + max(0.0, wait_seconds)
    interval = max(0.01, poll_seconds)
    while time.monotonic() < deadline:
        if all(os.path.isfile(path) for path in inputs):
            break
        time.sleep(min(interval, max(0.0, deadline - time.monotonic())))
    missing = [path for path in inputs if not os.path.isfile(path)]
    if missing:
        raise FileNotFoundError(
            f"FASTQ file(s) never appeared within {wait_seconds:g}s: {', '.join(missing)}"
        )


def merge_atomic(inputs, output: str) -> None:
    out_dir = os.path.dirname(os.path.abspath(output))
    os.makedirs(out_dir, exist_ok=True)
    fd, tmp = tempfile.mkstemp(
        prefix=os.path.basename(output) + ".tmp.", dir=out_dir
    )
    try:
        with os.fdopen(fd, "wb") as out:
            for path in inputs:
                if not os.path.isfile(path):
                    raise FileNotFoundError(f"merge input disappeared: {path}")
                with open(path, "rb") as fh:
                    # stream in chunks — fh.read() loads a whole ~13GB FASTQ
                    # into memory (MemoryError on a 3.7GB box; upstream shells
                    # cat the files, which streams)
                    shutil.copyfileobj(fh, out, length=64 * 1024 * 1024)
            out.flush()
            os.fsync(out.fileno())
        os.replace(tmp, output)
    except Exception:
        remove_path(tmp)
        raise


def main() -> None:
    args = parse_args()
    try:
        sample = validate_id(args.sample, "sample")
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(1)

    df = pd.read_csv(args.metadata, sep="\t")
    try:
        inputs, srr_ids = resolve_inputs(df, args, sample)
        wait_for_inputs(
            inputs, sample, args.metadata, args.separator,
            args.wait_seconds, args.poll_seconds,
        )
        merge_atomic(inputs, args.output)
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(1)

    # The merged output is now durable. Delete the consumed per-SRR FASTQs
    # (upstream temp(): keeping them doubles the pipeline's peak disk). Only
    # when no FASTQ of this sample remains on disk (both paired merges done,
    # or the single-end merge done) invalidate the per-sample dump marker.
    # While sibling merge rules are still consuming their read, the marker
    # stays present so the engine does not schedule the dump step again.
    try:
        for path in inputs:
            remove_path(path)
    except OSError as exc:
        print(f"error: failed to remove consumed FASTQ {path}: {exc}", file=sys.stderr)
        sys.exit(1)

    marker = marker_path(sample)
    if os.path.lexists(marker):
        if os.path.isdir(marker) and not os.path.islink(marker):
            print(f"error: dump marker path is a directory: {marker}", file=sys.stderr)
            sys.exit(1)
        leftovers = []
        for srr in srr_ids:
            for suffix in (".fastq", "_1.fastq", "_2.fastq"):
                candidate = f"sra/{srr}{suffix}"
                if os.path.lexists(candidate):
                    leftovers.append(candidate)
        if not leftovers:
            remove_path(marker)


if __name__ == "__main__":
    main()
