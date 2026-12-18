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
before any input is touched. Per-SRR FASTQs are deleted only after the
rename, and per-read completion markers (sra/<sample>.merge<read>.done) let
the last mate invalidate the shared dump marker. If a dump marker exists
while inputs are missing, the merge acquires a sample-wide lock and runs
dump_sra.recover_sample() (under this rule's download env, which declares
sra-tools) to stage and atomically publish only the missing, unconsumed
files; the dump marker is retained until recovery succeeds and all mates
complete. Waiting for normal dump outputs requires non-empty files, and all
dump/recovery publication is atomic so no partial final FASTQ is visible.
"""

import argparse
import os
import shutil
import sys
import tempfile
import time

import pandas as pd

import dump_sra
from _common import (
    clear_merge_markers,
    dump_marker_path,
    file_ready,
    merge_marker_path,
    remove_path,
    sample_lock,
    validate_id,
    write_text_atomic,
)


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
    return dump_marker_path(sample)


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
    return inputs, srr_ids, paired


def wait_for_inputs(inputs, sample: str, metadata: str, separator: str,
                    wait_seconds: float, poll_seconds: float) -> None:
    if all(file_ready(path) for path in inputs):
        return

    if os.path.lexists(marker_path(sample)):
        # A completion marker with missing inputs means an interrupted
        # cleanup or a stale marker. Serialize sample-wide recovery: the
        # first mate stages/publishes missing unconsumed files atomically
        # and leaves the marker present; a waiting sibling re-checks after
        # acquiring the lock and skips recovery when its files are ready.
        with sample_lock(sample):
            if not all(file_ready(path) for path in inputs):
                missing = [path for path in inputs if not file_ready(path)]
                print(
                    f"dump marker {marker_path(sample)} exists but FASTQ file(s) are missing "
                    f"({', '.join(missing)}); regenerating via sample-locked staging recovery",
                    file=sys.stderr,
                )
                dump_sra.recover_sample(metadata, separator, sample)
        if all(file_ready(path) for path in inputs):
            return
        missing = [path for path in inputs if not file_ready(path)]
        raise FileNotFoundError(
            "dump marker exists but FASTQ file(s) are still missing after "
            f"sample-locked recovery: {', '.join(missing)}"
        )

    missing = [path for path in inputs if not file_ready(path)]
    print(f"waiting for FASTQ file(s): {', '.join(missing)}", file=sys.stderr)
    deadline = time.monotonic() + max(0.0, wait_seconds)
    interval = max(0.01, poll_seconds)
    while time.monotonic() < deadline:
        if all(file_ready(path) for path in inputs):
            break
        time.sleep(min(interval, max(0.0, deadline - time.monotonic())))
    missing = [path for path in inputs if not file_ready(path)]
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
                if not file_ready(path):
                    raise FileNotFoundError(f"merge input missing or empty: {path}")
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


def _finish_merge_markers(sample: str, read: str, paired: str, srr_ids: list) -> None:
    """Record this read's completion and clean the shared dump marker.

    The dump marker is removed only after every required read side has a
    completion marker and no sample FASTQ remains. A failed/sibling recovery
    therefore cannot lose the dump marker and strand the next attempt in a
    90-minute poll.
    """
    dump_marker = marker_path(sample)
    if not os.path.lexists(dump_marker):
        remove_path(merge_marker_path(sample, read))
        return
    write_text_atomic(merge_marker_path(sample, read), "ok\n")
    required = (
        [merge_marker_path(sample, "1"), merge_marker_path(sample, "2")]
        if paired == "PAIRED"
        else [merge_marker_path(sample, "0")]
    )
    if not all(os.path.lexists(path) for path in required):
        return
    leftovers = []
    for srr in srr_ids:
        for suffix in (".fastq", "_1.fastq", "_2.fastq"):
            candidate = os.path.join("sra", f"{srr}{suffix}")
            if os.path.lexists(candidate):
                leftovers.append(candidate)
    if leftovers:
        return
    clear_merge_markers(sample)
    remove_path(dump_marker)


def main() -> None:
    args = parse_args()
    # Clear stale rule output and this read's completion marker before any
    # validation: an early failure must not leave an older matrix or marker
    # that looks like a completed rerun.
    try:
        remove_path(args.output)
    except OSError as exc:
        print(f"error: cannot clear stale output {args.output}: {exc}", file=sys.stderr)
        sys.exit(1)
    try:
        sample = validate_id(args.sample, "sample")
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(1)
    remove_path(merge_marker_path(sample, args.read))

    df = pd.read_csv(args.metadata, sep="\t")
    try:
        inputs, srr_ids, paired = resolve_inputs(df, args, sample)
        wait_for_inputs(
            inputs, sample, args.metadata, args.separator,
            args.wait_seconds, args.poll_seconds,
        )
        merge_atomic(inputs, args.output)
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(1)

    # The merged output is now durable. Serialize consumption cleanup and
    # completion markers with sample-locked recovery so R1/R2 cannot observe
    # a just-deleted mate before the sibling's completion marker is written.
    with sample_lock(sample):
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
        _finish_merge_markers(sample, args.read, paired, srr_ids)


if __name__ == "__main__":
    main()
