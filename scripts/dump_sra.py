#!/usr/bin/env python3
"""Port of the upstream data_conversion_pair / data_conversion_single rules.

Runs `fasterq-dump sra/<SRR>/<SRR>.sra -O sra` for every SRR of one sample.
Upstream schedules one job per SRR with a global cap of 2 concurrent dumps
(run.py --resources limit_dump=2). The port keeps the cap at the engine
level: each per-sample rule claims one `limit_dump` unit
([resource_groups] limit_dump = {max = 2}) and runs its SRRs sequentially
(one fasterq-dump process per rule instance), so at most two fasterq-dump
processes run across the workflow. A per-rule worker pool of 2 would multiply
with the engine cap to four concurrent dumps and is intentionally avoided.

fasterq-dump derives the output naming from the archive itself: paired-end
SRA archives produce sra/<SRR>_1.fastq + _2.fastq (upstream
data_conversion_pair outputs), single-end archives produce sra/<SRR>.fastq
(upstream data_conversion_single output). One script rule covers both —
the upstream needed two rules only because their DAG declared the output
names statically.

Resume note: each SRR's stale outputs and the sample marker are removed
before dumping; the marker is written atomically only after every SRR passes
verification. merge_reads.py invalidates the marker once it consumes the
FASTQs, so a later rerun regenerates them instead of polling for deleted
files.
"""

import argparse
import os
import subprocess
import sys

import pandas as pd

from _common import remove_path, validate_id


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--metadata", required=True)
    p.add_argument("--separator", default=",")
    p.add_argument("--sample", default=None,
                   help="dump only the SRRs of this GSM sample (per-sample rule)")
    return p.parse_args()


def expected_outputs(srr: str) -> list:
    """Candidate FASTQ outputs for verification (either shape is valid)."""
    return [f"sra/{srr}.fastq", f"sra/{srr}_1.fastq", f"sra/{srr}_2.fastq"]


def clear_stale_outputs(srr: str) -> None:
    for path in expected_outputs(srr):
        if os.path.isdir(path) and not os.path.islink(path):
            raise IsADirectoryError(f"refusing to remove directory output path: {path}")
        remove_path(path)


def dump(srr: str) -> None:
    # Upstream shell: fasterq-dump sra/{wildcards.sra} -O sra. {wildcards.sra}
    # is the .sra FILE — get_sra stores each download under
    # sra/<SRR>/<SRR>.sra. (Live: passing the sra/<SRR> directory made
    # fasterq-dump exit 0 without writing anything; the marker was then
    # written and the merge polled for 90 minutes for fastqs that never
    # appeared — v17 run end exit=1.)
    sra_file = f"sra/{srr}/{srr}.sra"
    if not os.path.isfile(sra_file):
        raise FileNotFoundError(f"SRA archive not found: {sra_file}")
    clear_stale_outputs(srr)
    completed = subprocess.run(["fasterq-dump", sra_file, "-O", "sra"], check=False)
    if completed.returncode != 0:
        raise RuntimeError(
            f"fasterq-dump failed for {srr} with exit code {completed.returncode}"
        )


def verify(srr: str) -> None:
    """fasterq-dump can exit 0 without producing output (see above); make
    that a hard failure instead of a silent one. Accept either the paired
    output shape (sra/{srr}_1.fastq + _2.fastq) or the single-end shape
    (sra/{srr}.fastq), matching what the archive actually contains, and
    require non-empty files so an empty placeholder cannot pass."""
    single = f"sra/{srr}.fastq"
    pair_1 = f"sra/{srr}_1.fastq"
    pair_2 = f"sra/{srr}_2.fastq"

    def nonempty(path: str) -> bool:
        return os.path.isfile(path) and os.path.getsize(path) > 0

    if not (nonempty(single) or (nonempty(pair_1) and nonempty(pair_2))):
        raise RuntimeError(
            f"fasterq-dump exited 0 but no non-empty FASTQ output for {srr} "
            f"(expected sra/{srr}.fastq or sra/{srr}_1.fastq + sra/{srr}_2.fastq)"
        )


def write_marker(sample: str) -> None:
    marker = os.path.join("sra", sample + ".dumped")
    tmp = f"{marker}.tmp.{os.getpid()}"
    try:
        with open(tmp, "w", encoding="utf-8") as fh:
            fh.write("ok\n")
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, marker)
    finally:
        remove_path(tmp)


def main() -> None:
    args = parse_args()
    try:
        sample = validate_id(args.sample, "sample") if args.sample is not None else None
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(1)

    df = pd.read_csv(args.metadata, sep="\t")
    if sample is not None:
        df = df[df["GSM"] == sample]
        if df.empty:
            print(f"error: sample {sample} not found in metadata", file=sys.stderr)
            sys.exit(1)

    srrs: list = []
    for value in df["SRR"].to_list():
        for item in str(value).split(args.separator):
            item = item.strip()
            if item:
                try:
                    srrs.append(validate_id(item, "SRR"))
                except ValueError as exc:
                    print(f"error: {exc}", file=sys.stderr)
                    sys.exit(1)

    # Preserve metadata order while ignoring duplicate SRR entries.
    srrs = list(dict.fromkeys(srrs))
    if not srrs:
        print("error: no SRR accessions found for the selected sample(s)", file=sys.stderr)
        sys.exit(1)

    os.makedirs("sra", exist_ok=True)
    marker = os.path.join("sra", sample + ".dumped") if sample is not None else None
    if marker is not None:
        # Invalidate a pre-existing marker before doing any work so a failed
        # rerun never leaves a stale "complete" marker behind.
        remove_path(marker)

    # Sequential per rule instance: the engine limit_dump=2 resource group is
    # the single global concurrency cap (two rule instances -> two dumps).
    for srr in srrs:
        try:
            dump(srr)
            verify(srr)
        except (OSError, RuntimeError, ValueError) as exc:
            print(f"error: {exc}", file=sys.stderr)
            sys.exit(1)

    if marker is not None:
        write_marker(sample)


if __name__ == "__main__":
    main()
