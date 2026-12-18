#!/usr/bin/env python3
"""Port of the upstream Snakefile get_sra run: block (logic identical).

Verifies locally downloaded .sra files exist and symlinks them into
sra/<SRR>/<SRR>.sra.

Fidelity note: the upstream block iterates metadata SRR values without
splitting; the port splits on the srr_separator like the upstream merge
input functions and run.py check_sra_files do (upstream get_sra itself has
a latent bug for multi-SRR rows).

Hardening note: symlinks are replaced atomically (temp symlink + rename), so
a stale or broken symlink at the destination is retargeted instead of raising
FileExistsError on rerun.
"""

import argparse
import os
import sys

import pandas as pd

from _common import validate_id


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--metadata", required=True)
    p.add_argument("--sra-data-path", default="sra")
    p.add_argument("--separator", default=",")
    return p.parse_args()


def link_sra(sra_id: str, sra_data_path: str) -> None:
    sra_id = validate_id(sra_id, "SRR")
    sra_file = os.path.join(sra_data_path, sra_id, f"{sra_id}.sra")
    if not os.path.isfile(sra_file):
        raise FileNotFoundError(f"SRA file not found: {sra_file}")

    output = os.path.join("sra", sra_id, f"{sra_id}.sra")
    os.makedirs(os.path.dirname(output), exist_ok=True)

    source_abs = os.path.realpath(sra_file)
    output_abs = os.path.realpath(output)
    if source_abs == output_abs:
        print(f"Using existing SRA file: {output}")
        return

    if os.path.isdir(output) and not os.path.islink(output):
        raise IsADirectoryError(f"refusing to replace directory with symlink: {output}")

    # Create the symlink beside the destination and rename over it: this
    # atomically replaces a valid, stale, or broken symlink (os.path.exists
    # returns False for a broken link, which used to raise FileExistsError).
    tmp = f"{output}.tmp.{os.getpid()}"
    try:
        if os.path.lexists(tmp):
            os.remove(tmp)
        os.symlink(source_abs, tmp)
        os.replace(tmp, output)
    finally:
        if os.path.lexists(tmp):
            os.remove(tmp)
    print(f"Created symlink: {output} -> {sra_file}")


def main() -> None:
    args = parse_args()
    df = pd.read_csv(args.metadata, sep="\t")

    for value in df["SRR"].to_list():
        for sra_id in str(value).split(args.separator):
            sra_id = sra_id.strip()
            if not sra_id:
                continue
            link_sra(sra_id, args.sra_data_path)


if __name__ == "__main__":
    main()
