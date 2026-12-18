#!/usr/bin/env python3
"""Port of the upstream data_conversion_pair / data_conversion_single rules.

Runs `fasterq-dump sra/<SRR>/<SRR>.sra -O <staging>` for every SRR of one
sample. Upstream schedules one job per SRR with a global cap of 2 concurrent
dumps (run.py --resources limit_dump=2). The port keeps the cap at the engine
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

Publication is staged: fasterq-dump writes into a private staging directory
under sra/, every output is verified non-empty, and files are published into
sra/ with atomic os.replace() only after all SRRs verify. Normal runs clear
the sample marker and stale outputs before dumping and write the marker
atomically after publication. recover_sample() is the resume path used by
merge_reads.py when a marker exists but FASTQs are missing: it keeps the
marker untouched until recovery fully succeeds, stages all SRRs, and publishes
only the missing files for read sides that have not already been consumed
(sibling merge completion markers), so a concurrent R1/R2 recovery cannot
clobber the other mate.
"""

import argparse
import os
import shutil
import subprocess
import sys
import tempfile

import pandas as pd

from _common import (
    clear_merge_markers,
    dump_marker_path,
    file_ready,
    merge_marker_path,
    remove_path,
    validate_id,
    write_text_atomic,
)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--metadata", required=True)
    p.add_argument("--separator", default=",")
    p.add_argument("--sample", default=None,
                   help="dump only the SRRs of this GSM sample (per-sample rule)")
    return p.parse_args()


def expected_outputs(srr: str) -> list:
    """Candidate FASTQ outputs at their final sra/ paths."""
    return [
        os.path.join("sra", f"{srr}.fastq"),
        os.path.join("sra", f"{srr}_1.fastq"),
        os.path.join("sra", f"{srr}_2.fastq"),
    ]


def clear_stale_outputs(srr: str) -> None:
    for path in expected_outputs(srr):
        if os.path.isdir(path) and not os.path.islink(path):
            raise IsADirectoryError(f"refusing to remove directory output path: {path}")
        remove_path(path)


def _sample_srrs(metadata: str, separator: str, sample):
    df = pd.read_csv(metadata, sep="\t")
    paired = None
    if sample is not None:
        rows = df.loc[df["GSM"] == sample]
        if rows.empty:
            raise ValueError(f"sample {sample} not found in metadata")
        if "paired" in rows.columns:
            paired = str(rows["paired"].tolist()[0]).strip().upper()
        df = rows
    srrs = []
    for value in df["SRR"].to_list():
        for item in str(value).split(separator):
            item = item.strip()
            if item:
                srrs.append(validate_id(item, "SRR"))
    srrs = list(dict.fromkeys(srrs))
    if not srrs:
        raise ValueError("no SRR accessions found for the selected sample(s)")
    return srrs, paired


def _run_fasterq_dump(srr: str, outdir: str) -> None:
    # Upstream shell: fasterq-dump sra/{wildcards.sra} -O sra. {wildcards.sra}
    # is the .sra FILE — get_sra stores each download under
    # sra/<SRR>/<SRR>.sra. (Live: passing the sra/<SRR> directory made
    # fasterq-dump exit 0 without writing anything; the marker was then
    # written and the merge polled for 90 minutes for fastqs that never
    # appeared — v17 run end exit=1.)
    sra_file = os.path.join("sra", srr, f"{srr}.sra")
    if not os.path.isfile(sra_file):
        raise FileNotFoundError(f"SRA archive not found: {sra_file}")
    try:
        completed = subprocess.run(
            ["fasterq-dump", sra_file, "-O", outdir], check=False
        )
    except OSError as exc:
        raise RuntimeError(
            f"could not execute fasterq-dump for {srr}: {exc}"
        ) from exc
    if completed.returncode != 0:
        raise RuntimeError(
            f"fasterq-dump failed for {srr} with exit code {completed.returncode}"
        )


def verify_in_dir(srr: str, directory: str) -> list:
    """Verify staged outputs for one SRR and return their basenames.

    fasterq-dump can exit 0 without producing output (see above); accept
    either the paired shape ({srr}_1.fastq + _2.fastq) or the single-end
    shape ({srr}.fastq), requiring non-empty files so an empty placeholder
    cannot pass.
    """
    single = os.path.join(directory, f"{srr}.fastq")
    pair_1 = os.path.join(directory, f"{srr}_1.fastq")
    pair_2 = os.path.join(directory, f"{srr}_2.fastq")
    if file_ready(single):
        return [f"{srr}.fastq"]
    if file_ready(pair_1) and file_ready(pair_2):
        return [f"{srr}_1.fastq", f"{srr}_2.fastq"]
    raise RuntimeError(
        f"fasterq-dump exited 0 but no non-empty FASTQ output for {srr} "
        f"(expected sra/{srr}.fastq or sra/{srr}_1.fastq + sra/{srr}_2.fastq)"
    )


def stage_srrs(srrs: list, staging_dir: str) -> dict:
    names_by_srr = {}
    for srr in srrs:
        _run_fasterq_dump(srr, staging_dir)
        names_by_srr[srr] = verify_in_dir(srr, staging_dir)
    return names_by_srr


def publish_staged(srrs: list, staging_dir: str, names_by_srr: dict,
                   only_names=None) -> list:
    """Atomically move staged outputs into sra/ (all or a selected set)."""
    published = []
    for srr in srrs:
        for name in names_by_srr[srr]:
            if only_names is not None and name not in only_names:
                continue
            src = os.path.join(staging_dir, name)
            if not file_ready(src):
                raise RuntimeError(f"staged output missing or empty: {src}")
            dst = os.path.join("sra", name)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            os.replace(src, dst)
            published.append(name)
    return published


def _make_staging(sample) -> str:
    return tempfile.mkdtemp(prefix=f".staging.{sample or 'all'}.", dir="sra")


def _cleanup_staging(path: str) -> None:
    shutil.rmtree(path, ignore_errors=True)


def write_marker(sample: str) -> None:
    write_text_atomic(dump_marker_path(sample), "ok\n")


def recover_sample(metadata: str, separator: str, sample: str) -> list:
    """Resume recovery for a sample whose dump marker exists but FASTQs are missing.

    Keeps the existing dump marker untouched until recovery fully succeeds
    (and even after success; the merge rules invalidate it once both sides
    have consumed their reads). Stages all SRRs into a private directory and
    publishes only missing files for read sides whose merge completion marker
    is absent; existing sibling FASTQs are never cleared or overwritten.
    Callers serialize this across processes with _common.sample_lock().
    """
    sample = validate_id(sample, "sample")
    srrs, paired = _sample_srrs(metadata, separator, sample)
    if paired not in ("PAIRED", "SINGLE"):
        raise ValueError(
            f"sample {sample} has paired='{paired}' in the metadata; expected PAIRED or SINGLE"
        )

    needed = set()
    if paired == "PAIRED":
        for read in ("1", "2"):
            if os.path.lexists(merge_marker_path(sample, read)):
                continue  # this mate was already merged and consumed
            for srr in srrs:
                name = f"{srr}_{read}.fastq"
                if not file_ready(os.path.join("sra", name)):
                    needed.add(name)
    else:
        if not os.path.lexists(merge_marker_path(sample, "0")):
            for srr in srrs:
                name = f"{srr}.fastq"
                if not file_ready(os.path.join("sra", name)):
                    needed.add(name)

    if not needed:
        return []

    os.makedirs("sra", exist_ok=True)
    staging = _make_staging(sample)
    try:
        names_by_srr = stage_srrs(srrs, staging)
        missing_staged = sorted(
            name for name in needed
            if not file_ready(os.path.join(staging, name))
        )
        if missing_staged:
            raise RuntimeError(
                "recovery dump did not produce expected staged output(s): "
                + ", ".join(missing_staged)
            )
        published = publish_staged(srrs, staging, names_by_srr, only_names=needed)
        return published
    finally:
        _cleanup_staging(staging)


def main() -> None:
    args = parse_args()
    try:
        sample = validate_id(args.sample, "sample") if args.sample is not None else None
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(1)

    os.makedirs("sra", exist_ok=True)
    if sample is not None:
        # Normal dump invalidates any previous marker/completion state early
        # so an early validation or dump failure cannot leave a stale marker.
        remove_path(dump_marker_path(sample))
        clear_merge_markers(sample)

    staging = None
    try:
        srrs, _paired = _sample_srrs(args.metadata, args.separator, sample)
        for srr in srrs:
            clear_stale_outputs(srr)
        staging = _make_staging(sample)
        names_by_srr = stage_srrs(srrs, staging)
        publish_staged(srrs, staging, names_by_srr)
    except (OSError, RuntimeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(1)
    finally:
        if staging is not None:
            _cleanup_staging(staging)

    if sample is not None:
        write_marker(sample)


if __name__ == "__main__":
    main()
