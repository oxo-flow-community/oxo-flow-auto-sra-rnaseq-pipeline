#!/usr/bin/env python3
"""Deterministic boundary stubs for external tools used by runtime tests.

Invoked through per-tool symlinks (fasterq-dump, fastp, STAR, samtools,
bamCoverage, Rscript). State and invocation records are written under
$STUB_STATE_DIR. Failure injection is controlled by $STUB_* environment
variables so every branch/failure path is deterministic without real data.
"""

import gzip
import json
import os
import shutil
import stat
import sys
import time
import uuid


def state_dir():
    path = os.environ.get("STUB_STATE_DIR")
    if not path:
        sys.exit("STUB_STATE_DIR is not set")
    os.makedirs(path, exist_ok=True)
    return path


def write_json(path, obj):
    tmp = f"{path}.tmp.{os.getpid()}.{uuid.uuid4().hex}"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, sort_keys=True)
    os.replace(tmp, path)


def record(tool, data):
    rec = {"tool": tool, "argv": sys.argv, "pid": os.getpid()}
    rec.update(data)
    path = os.path.join(state_dir(), f"{tool}-{time.time_ns()}-{os.getpid()}-{uuid.uuid4().hex[:8]}.json")
    write_json(path, rec)
    return rec


def env_list(name):
    raw = os.environ.get(name, "")
    return {item.strip() for item in raw.split(",") if item.strip()}


def sleep_env(name, default=0.0):
    try:
        value = float(os.environ.get(name, default))
    except ValueError:
        value = default
    if value > 0:
        time.sleep(value)


def tool_fasterq_dump():
    # argv: fasterq-dump sra/<SRR>/<SRR>.sra -O <outdir>
    start = time.time()
    args = sys.argv[1:]
    archive = next((a for a in args if a.endswith(".sra")), "")
    srr = os.path.basename(archive)[:-4] if archive else "UNKNOWN"
    outdir = "sra"
    if "-O" in args and args.index("-O") + 1 < len(args):
        outdir = args[args.index("-O") + 1]
    fail = srr in env_list("STUB_FASTERQ_FAIL_SRRS")
    empty = srr in env_list("STUB_FASTERQ_EMPTY_SRRS")
    paired = srr in env_list("STUB_PAIRED_SRRS")
    sleep_env("STUB_FASTERQ_SLEEP", 0.05)
    if fail:
        record("fasterq-dump", {"srr": srr, "outdir": outdir, "start": start, "end": time.time(), "failed": True})
        sys.exit(7)
    if empty:
        record("fasterq-dump", {"srr": srr, "outdir": outdir, "start": start, "end": time.time(), "empty": True})
        return
    os.makedirs(outdir, exist_ok=True)
    try:
        partial_sleep = float(os.environ.get("STUB_FASTERQ_PARTIAL_SLEEP", "0"))
    except ValueError:
        partial_sleep = 0.0

    def write_fastq(path, full_content):
        if partial_sleep > 0:
            with open(path, "w", encoding="utf-8") as fh:
                fh.write("@partial\n")
            time.sleep(partial_sleep)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(full_content)

    if paired:
        for side in ("1", "2"):
            path = os.path.join(outdir, f"{srr}_{side}.fastq")
            write_fastq(path, f"@{srr}_{side}\nACGTACGT\n+\nIIIIIIII\n")
    else:
        path = os.path.join(outdir, f"{srr}.fastq")
        write_fastq(path, f"@{srr}\nACGTACGT\n+\nIIIIIIII\n")
    record("fasterq-dump", {"srr": srr, "outdir": outdir, "start": start, "end": time.time(), "paired": paired})


def _fastp_sample(output):
    base = os.path.basename(output)
    if base.endswith("_R1.fq"):
        return base[:-6]
    if base.endswith("_R2.fq"):
        return base[:-6]
    if base.endswith(".fq"):
        return base[:-3]
    return base


def tool_fastp():
    start = time.time()
    args = sys.argv[1:]
    opts = {}
    i = 0
    while i < len(args):
        arg = args[i]
        if arg in ("-i", "-I", "-o", "-O", "-j", "-h", "-w"):
            opts[arg] = args[i + 1] if i + 1 < len(args) else ""
            i += 2
        else:
            i += 1
    out_key = "-o" if "-o" in opts else None
    sample = _fastp_sample(opts.get(out_key, "")) if out_key else "UNKNOWN"
    fail = sample in env_list("STUB_FASTP_FAIL_SAMPLES")
    empty = sample in env_list("STUB_FASTP_EMPTY_SAMPLES")
    sleep_env("STUB_FASTP_SLEEP", 0.05)
    missing = [opts[k] for k in ("-i", "-I") if k in opts and not os.path.isfile(opts[k])]
    if missing:
        record("fastp", {"sample": sample, "start": start, "end": time.time(), "missing": missing})
        sys.exit(3)
    if fail:
        if os.environ.get("STUB_FASTP_FAIL_PARTIAL") == "1" and out_key:
            with open(opts[out_key], "w", encoding="utf-8") as fh:
                fh.write("partial\n")
        record("fastp", {"sample": sample, "opts": opts, "start": start, "end": time.time(), "failed": True})
        if opts.get("-j"):
            os.makedirs(os.path.dirname(opts["-j"]) or ".", exist_ok=True)
        print("stub fastp forcing failure", file=sys.stderr)
        sys.exit(9)
    if empty:
        record("fastp", {"sample": sample, "opts": opts, "start": start, "end": time.time(), "empty": True})
        return
    def read_input(path):
        if path.endswith(".gz"):
            with gzip.open(path, "rb") as fh:
                return fh.read()
        with open(path, "rb") as fh:
            return fh.read()

    if opts.get("-i") and opts.get("-o"):
        with open(opts["-o"], "wb") as dst:
            dst.write(read_input(opts["-i"]))
    if opts.get("-I") and opts.get("-O"):
        with open(opts["-O"], "wb") as dst:
            dst.write(read_input(opts["-I"]))
    for key in ("-j", "-h"):
        if opts.get(key):
            os.makedirs(os.path.dirname(opts[key]) or ".", exist_ok=True)
            with open(opts[key], "w", encoding="utf-8") as fh:
                fh.write("{}\n")
    print("stub fastp done")
    print("stub fastp stderr line", file=sys.stderr)
    record("fastp", {"sample": sample, "opts": opts, "start": start, "end": time.time()})


def tool_star():
    start = time.time()
    args = sys.argv[1:]
    opts = {}
    i = 0
    while i < len(args):
        arg = args[i]
        if arg.startswith("--"):
            if arg in ("--genomeDir", "--runThreadN", "--readFilesIn", "--outFileNamePrefix",
                       "--outSAMtype", "--outBAMsortingThreadN", "--limitBAMsortRAM",
                       "--quantMode", "--sjdbGTFfile", "--outTmpKeep"):
                if arg == "--readFilesIn":
                    reads = []
                    i += 1
                    while i < len(args) and not args[i].startswith("--"):
                        reads.append(args[i])
                        i += 1
                    opts[arg] = reads
                    continue
                opts[arg] = args[i + 1] if i + 1 < len(args) else ""
                i += 2
            else:
                i += 1
        else:
            i += 1
    prefix = opts.get("--outFileNamePrefix", "02_read_align/UNKNOWN_")
    sample = os.path.basename(prefix)
    if sample.endswith("_"):
        sample = sample[:-1]
    reads = opts.get("--readFilesIn", [])
    if isinstance(reads, str):
        reads = [reads]
    missing = [p for p in reads if not os.path.isfile(p)]
    missing.append(opts.get("--genomeDir", "")) if not os.path.isdir(opts.get("--genomeDir", "")) else None
    if opts.get("--sjdbGTFfile") and not os.path.isfile(opts["--sjdbGTFfile"]):
        missing.append(opts["--sjdbGTFfile"])
    fail = sample in env_list("STUB_STAR_FAIL_SAMPLES")
    sleep_env("STUB_STAR_SLEEP", 0.05)
    if missing:
        record("STAR", {"sample": sample, "opts": opts, "start": start, "end": time.time(), "missing": missing})
        sys.exit(4)
    tmpdir = prefix + "_STARtmp"
    os.makedirs(tmpdir, exist_ok=True)
    with open(os.path.join(tmpdir, "tmp"), "w", encoding="utf-8") as fh:
        fh.write("STARtmp\n")
    if fail:
        with open(prefix + "Aligned.sortedByCoord.out.bam", "w", encoding="utf-8") as fh:
            fh.write("partial")
        record("STAR", {"sample": sample, "opts": opts, "start": start, "end": time.time(), "failed": True})
        sys.exit(5)
    os.makedirs(os.path.dirname(prefix) or ".", exist_ok=True)
    with open(prefix + "Aligned.sortedByCoord.out.bam", "w", encoding="utf-8") as bam:
        bam.write(f"BAM:{sample}\n")
    counts = [
        ("N_unmapped", 0, 0, 0),
        ("N_multimapping", 0, 0, 0),
        ("N_noFeature", 0, 0, 0),
        ("N_ambiguous", 0, 0, 0),
        ("ENSG000001", 10, 6, 4),
        ("ENSG000002", 20, 12, 8),
        ("ENSG000003", 30, 18, 12),
    ]
    with open(prefix + "ReadsPerGene.out.tab", "w", encoding="utf-8") as fh:
        for name, a, b, c in counts:
            fh.write(f"{name}\t{a}\t{b}\t{c}\n")
    with open(prefix + "Log.final.out", "w", encoding="utf-8") as fh:
        fh.write(f"stub STAR {sample} finished\n")
    shutil.rmtree(tmpdir, ignore_errors=True)
    record("STAR", {"sample": sample, "opts": opts, "start": start, "end": time.time()})


def tool_samtools():
    start = time.time()
    args = sys.argv[1:]
    if not args or args[0] != "index":
        sys.exit(2)
    bam = args[-1]
    sample = os.path.basename(bam).replace("_Aligned.sortedByCoord.out.bam", "")
    if not os.path.isfile(bam) or os.path.getsize(bam) == 0:
        record("samtools", {"sample": sample, "args": args, "start": start, "end": time.time(), "missing": True})
        sys.exit(6)
    sleep_env("STUB_SAMTOOLS_SLEEP", 0.02)
    with open(bam + ".bai", "w", encoding="utf-8") as fh:
        fh.write(f"BAI:{sample}\n")
    record("samtools", {"sample": sample, "args": args, "start": start, "end": time.time()})


def tool_bamcoverage():
    start = time.time()
    args = sys.argv[1:]
    opts = {}
    i = 0
    while i < len(args):
        if args[i].startswith("--") and i + 1 < len(args):
            opts[args[i]] = args[i + 1]
            i += 2
        elif args[i] in ("-b", "-o", "-p") and i + 1 < len(args):
            opts[args[i]] = args[i + 1]
            i += 2
        else:
            i += 1
    bam = opts.get("-b", "")
    out = opts.get("-o", "")
    sample = os.path.basename(out)[:-3] if out.endswith(".bw") else os.path.basename(out)
    bam_before = os.path.isfile(bam) and os.path.getsize(bam) > 0
    bai_before = os.path.isfile(bam + ".bai")
    record_start = {"tool": "bamCoverage", "sample": sample, "opts": opts, "start": start}
    if not (bam_before and bai_before):
        record("bamCoverage", dict(record_start, end=time.time(), missing=True, bam_before=bam_before, bai_before=bai_before))
        sys.exit(8)
    sleep_env("STUB_BAMTOBW_SLEEP", 0.05)
    bam_after = os.path.isfile(bam) and os.path.getsize(bam) > 0
    bai_after = os.path.isfile(bam + ".bai")
    fail = sample in env_list("STUB_BAMTOBW_FAIL_SAMPLES")
    if not (bam_after and bai_after):
        record("bamCoverage", dict(record_start, end=time.time(), missing_after=True, bam_before=bam_before, bai_before=bai_before, bam_after=bam_after, bai_after=bai_after))
        sys.exit(9)
    if fail:
        record("bamCoverage", dict(record_start, end=time.time(), failed=True, bam_after=bam_after, bai_after=bai_after))
        sys.exit(10)
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(f"BW:{sample}:gs={opts.get('--effectiveGenomeSize', '')}:bs={opts.get('--binSize', '')}:norm={opts.get('--normalizeUsing', '')}\n")
    record("bamCoverage", dict(record_start, end=time.time(), bam_after=bam_after, bai_after=bai_after))


def tool_rscript():
    start = time.time()
    args = sys.argv[1:]
    # Rscript <script> <counts> <metadata> <out>
    if len(args) < 4:
        record("Rscript", {"args": args, "start": start, "end": time.time(), "usage": True})
        sys.exit(2)
    script, counts, metadata, out = args[0], args[1], args[2], args[3]
    if not os.path.isfile(counts) or not os.path.isfile(metadata):
        record("Rscript", {"args": args, "start": start, "end": time.time(), "missing": True})
        sys.exit(11)
    if env_list("STUB_RSCRIPT_FAIL"):
        if os.environ.get("STUB_RSCRIPT_FAIL_PARTIAL") == "1":
            os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
            with open(out, "w", encoding="utf-8") as fh:
                fh.write("partial")
        record("Rscript", {"args": args, "start": start, "end": time.time(), "failed": True})
        sys.exit(12)
    sleep_env("STUB_RSCRIPT_SLEEP", 0.02)
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(f"RDS:{script}:{os.path.getsize(counts)}:{os.path.getsize(metadata)}\n")
    record("Rscript", {"args": args, "start": start, "end": time.time()})


TOOLS = {
    "fasterq-dump": tool_fasterq_dump,
    "fastp": tool_fastp,
    "STAR": tool_star,
    "samtools": tool_samtools,
    "bamCoverage": tool_bamcoverage,
    "Rscript": tool_rscript,
}


def main():
    tool = os.path.basename(sys.argv[0])
    if tool not in TOOLS:
        sys.exit(f"unknown stub tool: {tool}")
    TOOLS[tool]()


if __name__ == "__main__":
    main()
