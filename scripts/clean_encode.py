#!/usr/bin/env python3
"""Port of the upstream Snakefile_ENCODE data_clean_pair rule and its
get_raw_data input function.

The ENCODE metadata names the input FASTQ files per sample via the
R1_file_accession / R2_file_accession columns (file name != sample name),
which oxo-flow static inputs cannot express — the port moves the fastp
invocation into a per-sample script rule, like the other metadata-driven
rules of this port (get_sra, sra_dump, merge_reads).

Runs the upstream fastp arguments:
  fastp -w 8 -i 00_raw_data/{R1}.fastq.gz [-I 00_raw_data/{R2}.fastq.gz]
        -o 01_clean_data/{sample}_R1.fq [-O 01_clean_data/{sample}_R2.fq]
        -j log/{sample}.json -h log/{sample}.html
with stdout/stderr redirected to log/{sample}_fastp.log.
(--mode single omits the -I/-O pair, mirroring the fixed upstream single-end
path of the main Snakefile's data_clean_single rule; the upstream ENCODE
file has no single-end clean rule and its fixed -I {input[1]} would IndexError.)

Hardening notes:
- No shell is involved: subprocess.run receives an argv list, so metadata
  values can never be interpreted by a shell. Identifiers are additionally
  validated as single safe path components.
- stdout/stderr are redirected explicitly with file handles instead of a
  shell redirection operator, which dash backgrounds (silent failure).
- Stale outputs are removed first, outputs are validated as non-empty after
  fastp returns, and partial outputs are removed on failure.

Fidelity note: the workflow routes samples by [[sample_groups]] metadata
(runtype = "paired-ended" / "single-ended"); the metadata `runtype` column
is authoritative, so a sample declared in the wrong group fails fast here
instead of producing a wrong-shaped file.
"""

import argparse
import os
import subprocess
import sys

import pandas as pd

from _common import remove_path, validate_id

FASTP_THREADS = 8  # upstream fastp_threads = 8 (baked, like data_clean_pair)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--metadata", required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--mode", required=True, choices=["paired", "single"])
    return p.parse_args()


def output_paths(mode: str, sample: str) -> list:
    if mode == "paired":
        return [f"01_clean_data/{sample}_R1.fq", f"01_clean_data/{sample}_R2.fq"]
    return [f"01_clean_data/{sample}.fq"]


def build_fastp_argv(mode: str, sample: str, r1: str, r2: str = "",
                     outputs=None):
    outputs = outputs if outputs is not None else output_paths(mode, sample)
    logs = [
        "-j", f"log/{sample}.json",
        "-h", f"log/{sample}.html",
    ]
    if mode == "paired":
        argv = [
            "fastp", "-w", str(FASTP_THREADS),
            "-i", r1, "-I", r2,
            "-o", outputs[0], "-O", outputs[1],
        ] + logs
    else:
        argv = [
            "fastp", "-w", str(FASTP_THREADS),
            "-i", r1,
            "-o", outputs[0],
        ] + logs
    return argv, outputs


def main() -> None:
    args = parse_args()
    try:
        sample = validate_id(args.sample, "sample")
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(1)

    # Clear stale rule outputs/log before metadata validation: an early
    # validation failure must not leave an older output that looks valid.
    outputs = output_paths(args.mode, sample)
    log_path = f"log/{sample}_fastp.log"
    os.makedirs("log", exist_ok=True)
    os.makedirs("01_clean_data", exist_ok=True)
    for path in outputs:
        if os.path.isdir(path) and not os.path.islink(path):
            print(f"error: output path is a directory: {path}", file=sys.stderr)
            sys.exit(1)
        remove_path(path)
    remove_path(log_path)

    df = pd.read_csv(args.metadata, sep="\t")

    rows = df.loc[df["sample"].astype(str) == sample]
    if rows.empty:
        print(f"error: sample {sample} not found in metadata", file=sys.stderr)
        sys.exit(1)
    row = rows.iloc[0]

    runtype = str(row["runtype"]).strip().lower()
    expected = "paired-ended" if args.mode == "paired" else "single-ended"
    if runtype != expected:
        print(
            f"error: sample {sample} has runtype='{runtype}' in the metadata but "
            f"this is the {args.mode}-end clean rule (expected '{expected}'); "
            f"move it to the matching [[sample_groups]] entry",
            file=sys.stderr,
        )
        sys.exit(1)

    try:
        r1_acc = validate_id(row["R1_file_accession"], "R1 accession")
        r2_acc = ""
        if args.mode == "paired":
            r2_acc = validate_id(row["R2_file_accession"], "R2 accession")
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(1)

    r1 = f"00_raw_data/{r1_acc}.fastq.gz"
    r2 = f"00_raw_data/{r2_acc}.fastq.gz" if args.mode == "paired" else ""
    if not os.path.isfile(r1):
        print(f"error: input FASTQ not found: {r1}", file=sys.stderr)
        sys.exit(1)
    if args.mode == "paired" and not os.path.isfile(r2):
        print(f"error: input FASTQ not found: {r2}", file=sys.stderr)
        sys.exit(1)

    argv, outputs = build_fastp_argv(args.mode, sample, r1, r2, outputs=outputs)

    with open(log_path, "wb") as log_fh:
        completed = subprocess.run(argv, stdout=log_fh, stderr=subprocess.STDOUT, check=False)

    if completed.returncode != 0:
        for path in outputs:
            remove_path(path)
        print(
            f"error: fastp failed for sample {sample} with exit code "
            f"{completed.returncode}; see {log_path}",
            file=sys.stderr,
        )
        sys.exit(completed.returncode if completed.returncode > 0 else 1)

    for path in outputs:
        if not os.path.isfile(path) or os.path.getsize(path) == 0:
            for out in outputs:
                remove_path(out)
            print(
                f"error: fastp exited 0 but did not produce a non-empty output: {path}",
                file=sys.stderr,
            )
            sys.exit(1)


if __name__ == "__main__":
    main()
