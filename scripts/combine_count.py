#!/usr/bin/env python3
"""Port of the upstream combine_count run: block (logic identical).

Hardening note: stale output is cleared on start and the new matrix is
written to a temporary file in the output directory and renamed atomically,
so a failed/partial write can never masquerade as a valid matrix.
"""

import argparse
import os
import sys
import tempfile

import pandas as pd

from _common import remove_path


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts", nargs="+", default=[])
    # Whitespace-safe invocation from a POSIX shell rule: the rule passes the
    # engine-injected comma-separated sample list and the counts directory;
    # the script derives the exact per-sample paths itself (one argparse value
    # each instead of a raw `{input}` placeholder that would word-split paths
    # containing spaces).
    p.add_argument("--counts-dir", default=None)
    p.add_argument("--samples-list", default=None)
    p.add_argument("--metadata", required=True)
    p.add_argument("--output", required=True)
    args = p.parse_args()
    if not args.counts:
        if not args.counts_dir or args.samples_list is None:
            p.error("provide --counts or both --counts-dir and --samples-list")
        samples = [s.strip() for s in args.samples_list.split(",") if s.strip()]
        args.counts = [
            os.path.join(args.counts_dir, f"{sample}_ReadsPerGene.out.tab")
            for sample in samples
        ]
    return args


def main() -> None:
    args = parse_args()

    # Clear any stale output first: a failed rerun (bad input, mismatch) must
    # not leave an older count matrix that could be mistaken for fresh.
    out_dir = os.path.dirname(os.path.abspath(args.output))
    os.makedirs(out_dir, exist_ok=True)
    remove_path(args.output)

    # No count files usually means the sample groups are empty (a
    # mis-configured workflow) — fail with a hint instead of an IndexError.
    if not args.counts:
        print(
            "error: no per-sample count files matched (--counts is empty); "
            "declare samples in [[sample_groups]] and keep them in sync with "
            "the GSM column of the metadata file",
            file=sys.stderr,
        )
        sys.exit(1)

    # Fail fast when [config] db_id drifts from the metadata file name
    # (upstream derives DB_ID from the metadata at load time).
    expected_db_id = os.path.basename(args.metadata).replace(".txt", "")
    out_db_id = os.path.basename(args.output).replace(".tsv", "")
    if expected_db_id != out_db_id:
        print(
            f"error: db_id mismatch — metadata '{args.metadata}' implies db_id "
            f"'{expected_db_id}' but the declared output is '{args.output}'",
            file=sys.stderr,
        )
        sys.exit(1)

    for path in args.counts:
        if not os.path.isfile(path):
            print(f"error: count file not found: {path}", file=sys.stderr)
            sys.exit(1)

    df = pd.read_csv(args.counts[0], header=None, sep="\t", index_col=0)
    df = df.iloc[:, [0]]
    rename_dict = {1: os.path.basename(args.counts[0]).replace("_ReadsPerGene.out.tab", "")}
    df = df.rename(columns=rename_dict)
    for file in args.counts[1:]:
        df2 = pd.read_csv(file, header=None, sep="\t", index_col=0)
        df2 = df2.iloc[:, [0]]
        rename_dict = {1: os.path.basename(file).replace("_ReadsPerGene.out.tab", "")}
        df2 = df2.rename(columns=rename_dict)
        df = df2.merge(df, left_index=True, right_index=True)

    fd, tmp = tempfile.mkstemp(prefix=os.path.basename(args.output) + ".tmp.", dir=out_dir)
    os.close(fd)
    try:
        df.to_csv(tmp, sep="\t", encoding="utf-8")
        if not os.path.isfile(tmp) or os.path.getsize(tmp) == 0:
            raise RuntimeError("combined count matrix is empty")
        os.replace(tmp, args.output)
    except Exception as exc:
        remove_path(tmp)
        remove_path(args.output)
        print(f"error: failed to write count matrix {args.output}: {exc}", file=sys.stderr)
        sys.exit(1)
    finally:
        remove_path(tmp)


if __name__ == "__main__":
    main()
