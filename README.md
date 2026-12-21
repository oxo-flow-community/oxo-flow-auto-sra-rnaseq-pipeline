# oxo-flow-auto-sra-rnaseq-pipeline — SRA-powered RNA-seq: .sra archives to differential expression

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-auto-sra-rnaseq-pipeline-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-auto-sra-rnaseq-pipeline-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-auto-sra-rnaseq-pipeline-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-auto-sra-rnaseq-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-auto-sra-rnaseq-pipeline/actions/workflows/ci.yml)

> ⇄ Official port of [`xuzhougeng/auto_sra_rnaseq_pipeline`](https://github.com/xuzhougeng/auto_sra_rnaseq_pipeline) @ `923b9e9`
> — same tools, same versions, same commands. Part of the
> [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

Automated RNA-seq processing from locally downloaded SRA archives to
differential expression results. The workflow verifies and symlinks your
`.sra` files, converts them to FASTQ with fasterq-dump, merges multiple SRR
runs per sample, trims with fastp, aligns with STAR (producing gene counts
and coordinate-sorted BAMs), indexes BAMs, generates BPM-normalized bigWig
signal tracks, merges the per-sample count tables into one matrix, and runs
DESeq2 differential analysis with ashr shrinkage using the sample groups
from your metadata table.

## Installation

### 1. Install oxo-flow

Requires **oxo-flow ≥ 0.15.0** (wildcard-scoped `when` predicates and
sample-group metadata are used for the single-end routing). The workflow
runs on older engines too — unknown `[workflow]` keys are ignored — but
the failure-email hook below only fires on **oxo-flow ≥ 0.17.0**. Release
binary (recommended):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/latest/download/oxo-flow-latest-x86_64-unknown-linux-gnu.tar.gz
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
```

Alternative: `conda install -c bioconda oxo-flow-cli` (the bioconda package
may lag behind releases; other platform binaries are on the releases page).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-auto-sra-rnaseq-pipeline.git
```

### 3. Requirements

- **Reference data**: a STAR index directory (`config.index`, e.g.
  `/data/reference/genome/GRCh38/STAR`) and a GTF matching the STAR index
  (`config.GTF`). `config.effective_genome_size` defaults to the upstream
  human GRCh38 value `2913022398` used by `bamCoverage`; override it for
  non-human references. `main_encode.oxoflow` ships with GRCh38 paths as
  placeholders — replace both with an index/GTF **matching your metadata's
  organism** before running (the bundled fixtures are yeast, so a live
  ENCODE test needs the config edited accordingly; DGE additionally
  expects Ensembl ENSG gene IDs — see the Fidelity table).
- **Input data**: pre-downloaded SRA archives at
  `<sra_data_path>/<SRR>/<SRR>.sra` (default `sra/…`), and a metadata TSV
  (one row per sample) with the columns:
  `Dataset GSE GSM gene method celline group group_name type platform SRR paired`.
  Multiple SRR runs per sample are comma-joined in the `SRR` column
  (separator configurable via `srr_separator`; it is single-quoted on
  script command lines so shell metacharacters such as `;` and `|` pass
  through literally). The `group` column holds the DESeq2 design groups
  (`treat` / `control`).
- **Compute**: up to 20 threads / 10 GB per rule (`align_and_count`), at
  most 2 concurrent STAR alignments (`limit_align = { max = 2 }`, 1 unit
  per align rule), 8 threads (`data_clean_pair`), 10 (`bamtobw`), 4
  (`build_bam_index`).
- **Tools**: conda environments with pinned versions — see `envs/`
  (`align`, `preprocess`, `download`, `count`, `deseq2`). oxo-flow sets up
  each environment automatically on first run. `sra_dump` and the three
  merge rules run in the `download` env because merge resume recovery may
  invoke `fasterq-dump`; `get_sra` and `combine_count` use `count`.

## Usage

```bash
# 1. Place your metadata at <metadata> (default test/fixtures/metadata/D21122_6sample.txt)
#    and your .sra files at <sra_data_path>/<SRR>/<SRR>.sra (default sra/<SRR>/<SRR>.sra)
# 2. Edit main.oxoflow:
#    - [[sample_groups]] samples  — keep in sync with the GSM column of your metadata
#    - [config] metadata / db_id  — metadata TSV path and its file stem
#                                   (shipped default: test/fixtures/metadata/D21122_6sample.txt
#                                   with db_id = "D21122_6sample")
#    - [config] index / GTF       — your STAR index directory and GTF
# 3. Preview the plan
oxo-flow dry-run main.oxoflow
# 4. Run
oxo-flow run main.oxoflow -j 8
```

Results: merged count matrix `03_merged_counts/<DB_ID>.tsv`, bigWig tracks
`04_bigwig/<sample>.bw`, DESeq2 results `05_DGE_analysis/<DB_ID>.Rds`
(exprSet + metadata + ashr-shrunk diffResults). Intermediates
(`00_raw_data`, `01_clean_data`, `02_read_align`) are cleaned up when the
run finishes, as in the upstream workflow (`DGE_analysis` depends on every
`bamtobw` and `build_bam_index` instance before deleting `02_read_align`).

### Optional success email (no secrets in config or argv)

Set `mail = true`, `sender`, `mail_to`, and point `sender_password_file` at
a host-side file containing the SMTP password with `0600` permissions (group
or world access is rejected and the file is never passed on the command
line). The DGE shell invokes `send_mail.py` with the file path only; SMTP,
socket, and timeout failures are reported without leaking the password and
remain best-effort (exit 0), while a missing/insecure credential file is a
configuration error. `scripts/send_mail.py` can still read
`OXO_SMTP_PASSWORD` for direct manual invocation, but oxo-flow strips host
environment variables from rule processes, so the workflow uses the file.

### Single-end samples

The metadata `paired` column routes each sample to the paired-end or
single-end branch (upstream routes the same way at load time). The port
declares the branch as sample-group metadata: keep every sample in the
`[[sample_groups]]` entry matching its `paired` value — `cohort` for
PAIRED, `single` for SINGLE (`merge_reads.py` fails fast on a mismatch).
The bundled example dataset (D21122_6sample) is all-PAIRED, so the `single`
group ships empty. `test/fixtures/metadata/D21122_single_example.txt` shows
the single-end metadata shape (placeholder SRR accessions — replace them
with real ones).

### ENCODE entry point (main_encode.oxoflow)

For ENCODE-style metadata (pre-downloaded FASTQs; columns `sample`,
`R1_file_accession`, `R2_file_accession`, `runtype` …), use the second
entry point:

```bash
oxo-flow run main_encode.oxoflow -j 8
```

Keep its `[[sample_groups]]` (`paired`/`single`) in sync with the
metadata `sample` and `runtype` columns.
Keep its `[[sample_groups]]` (`paired`/`single`) in sync with the
metadata `sample` and `runtype` columns.

The `R1_file_accession`/`R2_file_accession` values must be **bare file
stems without the `.fastq.gz` suffix** — `scripts/clean_encode.py` looks
for `00_raw_data/<accession>.fastq.gz` and appends the extension itself
(a value like `DRR392088_1.fastq.gz` fails with
`input FASTQ not found: 00_raw_data/DRR392088_1.fastq.gz.fastq.gz`).
Leave `R2_file_accession` empty for single-ended rows.

### Batch mode (upstream run.py)

`scripts/run_batch.py` processes every metadata file in a directory, one
`oxo-flow run` each, with the upstream validation and notification flow
(needs the workflow's conda env with python/pandas, e.g. `envs/count.yaml`):

```bash
python scripts/run_batch.py metadata/ --workflow main.oxoflow --cores 79
```

### Cluster mode

```bash
oxo-flow run main.oxoflow --profile slurm    # submits to SLURM (see profiles/slurm.toml)
```

All rules are cluster-eligible — no `localrule = true` declarations remain —
so the slurm backend submits every rule as a scheduler job. Inputs and
outputs of the access/conversion/merge rules (`get_sra`, `sra_dump`,
`merge_R1_data`, `merge_R2_data`, `merge_data`) live on the shared workdir
paths (the staged `.sra` references, symlinks, dumped and merged FASTQ), so
they run on compute nodes like the rest of the workflow. Engine 0.36 also
rejects workflow/rule execution hooks (`on_error`, `on_success`, `pre_exec`)
on the cluster path (Traitome/oxo-flow#1599), so the upstream onsuccess
cleanup (`rm -rf 02_read_align`) and optional success email now run inside
the `DGE_analysis` rule shell (after every BAM consumer completes), and the
`pre_exec = "mkdir -p ..."` directory setup runs at the top of the
`fastp`/`STAR` rule shells; the optional upstream `onerror` failure-email
hook is not declared (mail defaults false, as upstream) until the engine
supports cluster hooks.

## Fidelity

| Upstream rule | oxo-flow rule | Tool (version) | Notes |
|---|---|---|---|
| get_sra | `get_sra` | python 3.11 + pandas 3.0.5 | run: block ported to `scripts/get_sra.py` (identical symlink logic, hardened: identifiers validated, symlinks replaced atomically via temp-link + rename so stale/broken links are retargeted instead of raising `FileExistsError`). Single-instance script rule (oxo-flow fans out over `{sample}`/`{pair_id}` only); iterates the same metadata SRR values. Splits multi-SRR values on `srr_separator` like the upstream merge input functions; the ported `check_sra_files` uses the same configured separator (upstream hardcoded a comma), and upstream `get_sra` itself does not split — latent bug for multi-SRR rows. No declared outputs (per-SRR paths are dynamic). |
| data_conversion_pair | `sra_dump` | sra-tools 3.1.1 | `fasterq-dump sra/<SRR> -O <staging>` identical per SRR, one rule instance per sample; global `limit_dump` cap preserved: `[resource_groups] limit_dump = { max = 2 }` (upstream run.py `--resources limit_dump=2`). Each rule instance runs its SRRs sequentially (one fasterq-dump worker per rule, so two instances = at most two concurrent dumps; the old per-rule 2-worker pool multiplied to four). Normal runs clear the marker/merge-completion markers and stale outputs before staging, verify non-empty outputs, publish all files atomically with `os.replace`, then write the marker atomically. `recover_sample()` (called by merge rules in the `download` env) stages and atomically publishes only missing, unconsumed read-side files while keeping the existing marker until recovery succeeds. The `when = "wildcard.paired == 'PAIRED'"` gate routes it to paired samples. Script deps (python/pandas) join the download env — oxo-flow runs one environment per rule, upstream split input function (base env) and command (download env). |
| data_conversion_single | `sra_dump` (same rule) | sra-tools 3.1.1 | Ported: fasterq-dump derives the output naming from the archive itself, so the two upstream rules collapse into one script rule (single-end archives produce `sra/{SRR}.fastq`; `scripts/dump_sra.py` verifies either output shape). Upstream needed two rules only because its DAG declared the output names statically. Per-sample routing via sample-group metadata (`paired = "PAIRED"/"SINGLE"`) + `when` gates. |
| merge_R1_data | `merge_R1_data` | coreutils `cat` (via python script) | Input function `get_merged_input_data_R1` ported to `scripts/merge_reads.py --read 1`; identical `cat … > 00_raw_data/{sample}_R1.fq` semantics but written atomically (temp in output dir + fsync + rename) before consuming/deleting per-SRR FASTQs. Runs in `envs/download.yaml` (python/pandas + sra-tools) because a dump marker with missing FASTQs triggers sample-locked, staged `fasterq-dump` recovery instead of a 90-minute poll; recovery publishes only missing unconsumed files for this read side and keeps the marker until all mates complete. Per-read completion markers (`sra/<sample>.merge<read>.done`) let the last mate invalidate the shared dump marker without a concurrent R1/R2 recovery clobbering the other mate. Gated to PAIRED samples. `limit_merge` cap preserved: 1 unit per rule + `[resource_groups] limit_merge = { max = 2 }` (upstream run.py `--resources limit_merge=2`). |
| merge_R2_data | `merge_R2_data` | coreutils `cat` (via python script) | Same as above, `--read 2`, in the download env. |
| merge_data | `merge_data` | coreutils `cat` (via python script) | Ported single-end branch: `scripts/merge_reads.py --read 0` consumes `sra/{SRR}.fastq` and writes `00_raw_data/{sample}.fq` atomically with sample-locked recovery, per-read marker completion, and dump-marker invalidation; runs in the download env; gated to SINGLE samples; same `limit_merge` cap. `--read 0` fails fast on a PAIRED sample (metadata `paired` column), matching upstream run.py's validation. |
| data_clean_pair | `data_clean_pair` | fastp 1.3.6 | Same fastp flags (`-w`, `-i/-I`, `-o/-O`, `-j log/{sample}.json`, `-h log/{sample}.html`); stdout/stderr redirected POSIX-portably with `> log/{sample}_fastp.log 2>&1` (the upstream bash-only `&>` backgrounds fastp under dash), strict shell, stale outputs removed, partial outputs removed on failure, non-empty outputs asserted. Gated to PAIRED samples. Upstream does not pin fastp; resolved from bioconda on 2026-08-15. Threads 8 (upstream `fastp_threads` baked into `[rules.resources]`). |
| data_clean_single | `data_clean_single` | fastp 1.3.6 | Ported single-end branch: same fastp flags minus `-I/-O` (`-i 00_raw_data/{sample}.fq -o 01_clean_data/{sample}.fq`), strict shell with stale/partial cleanup and portable log redirection, threads 8; gated to SINGLE samples. |
| align_and_count | `align_and_count` | star 2.7.11b | Command byte-identical (flags, `--outFileNamePrefix`, `--limitBAMsortRAM $((10000 * 1000000))`, `--quantMode GeneCounts`, `--outTmpKeep None`, `mv …_Log.final.out` to log), wrapped in strict shell with stale/partial output cleanup and non-empty assertions. Threads 20 (upstream `star_threads` baked in); gated to PAIRED samples. Concurrency is capped at 2 concurrent STARs in both entry points (`limit_align = { max = 2 }`, 1 unit claimed per align rule; 2 × 20 threads fits a 64-core shared box). The attempt-based memory escalation lambda (`10000` first attempt, `60000*(attempt-1)` after) is not expressible — the port pins the first-attempt value (`resources.memory = "10G"`). star bumped 2.7.1a → 2.7.11b: the 2019-era binary stalls on modern hosts (live: 20h spin, zero progress). |
| build_bam_index | `build_bam_index` | samtools 1.22 | `samtools index -@ 4 {input}` identical; strict shell clears a stale `.bai` first, removes it on failure, and asserts a non-empty index. samtools 1.22 pinned (1.24's htslib conflicts with star 2.7.11b; combo live-verified). |
| bamtobw | `bamtobw` | deeptools 3.5.6 | Same arguments (`-p 10 --binSize 50 --effectiveGenomeSize <config> --normalizeUsing BPM -b … -o 04_bigwig/{sample}.bw`) with `--effectiveGenomeSize {config.effective_genome_size}`; default `2913022398` is the upstream human GRCh38 value, override for non-human references. Strict shell with stale/partial cleanup and non-empty assertion. Upstream does not pin deeptools; resolved from bioconda on 2026-08-15. |
| combine_count | `combine_count` | python 3.11 + pandas 3.0.5 | run: block ported verbatim to `scripts/combine_count.py` (same merge order and column renaming); per-sample counts gathered via `expand_inputs` over the sample list (the DAG/freshness edge) and passed to the script as `--counts-dir 02_read_align --samples-list "{config.samples_list}"` inside a POSIX shell rule whose path placeholders are double-quoted, so metadata/SRA/output paths containing whitespace stay one argv element; the script also keeps `--counts` for direct callers. Adds a fail-fast check that `[config] db_id` matches the metadata file name (upstream derives DB_ID at load time). Upstream runs in the snakemake base env (`snakemake==8.16 pandas`); snakemake itself is not needed — oxo-flow is the orchestrator. |
| DGE_analysis | `DGE_analysis` | R 4.3.2, DESeq2 1.42.0, ashr 2.2.63, data.table 1.17.8 | `scripts/DESeq2_diff.R` ported verbatim (design `~group`, contrast `treat`/`control`, `lfcShrink(type="ashr")`, saves exprSet + metadata + diffResults to the .Rds path). `depends_on = ["bamtobw", "build_bam_index"]` ensures every 02_read_align BAM consumer has finished before terminal cleanup. Strict shell clears a stale Rds, removes partial output on Rscript failure, and keeps 02_read_align if analysis fails. Env pins from the upstream Dockerfile (r432 env); r-data.table 1.17.8 pinned (1.18.4 requires r-base >= 4.4 and cannot solve with the pinned r-base 4.3.2); python added for the on_success mail hook. |
| onsuccess | `DGE_analysis` shell (in-rule) | shell + smtplib | Upstream workflow-level `onsuccess` (`rm -rf 02_read_align` + optional email) runs at the end of the final rule's shell: after Rscript succeeds and all bamtobw/build_bam_index instances are complete, `rm -rf -- 02_read_align` cleans the align intermediates and, when `mail = true`, `scripts/send_mail.py` sends the success email best-effort. The SMTP password is never in config/argv: it is read from a host-side `0600` `sender_password_file` (group/world access rejected); SMTP/OSError/timeout failures are printed without the secret and exit 0, while missing/insecure credentials fail closed (no `|| true` masking). Upstream `client.quit()` NameError fixed. `mail` defaults false, as upstream. Implemented in-rule rather than as `on_success` because engine 0.36 rejects lifecycle hooks on the Slurm cluster path (Traitome/oxo-flow#1599). |
| onerror | not declared (upstream failure email) | — | The upstream workflow-level `onerror` failure email is not declared because engine 0.36 rejects `[workflow] on_error` hooks on the Slurm cluster path (Traitome/oxo-flow#1599); `mail` defaults false (no-op upstream by default). The login-side batch runner's bark/feishu notifications (`scripts/notify.py`) remain available. Restore the hook once the engine supports cluster lifecycle hooks. |
| Snakefile_ENCODE | `main_encode.oxoflow` (8 rules) | fastp 1.3.6, star 2.7.11b, samtools 1.22, deeptools 3.5.6, R 4.3.2 | Ported entry point: ENCODE metadata columns (`R1_file_accession`/`R2_file_accession`/`runtype`), `scripts/DESeq2_diff_encode.R` copied verbatim, pre-downloaded FASTQ inputs. `get_raw_data` input function → `scripts/clean_encode.py`: same fastp flags but invoked as an argv list with `subprocess.run` (no `shell=True`, no `&>`; identifiers validated; explicit stdout/stderr log redirection; stale/partial outputs removed and non-empty outputs validated). The shipped `ENCODE_example.txt` fixture is comment-free so pandas reads it directly. Two upstream latent bugs fixed (documented deviations): `data_clean_pair` IndexErrors on single-ended samples, and `align_and_count` declares fixed r1/r2 inputs — both split into paired/single rules gated by `runtype`. DGE terminal cleanup is ordered after all BAM consumers as in the main workflow. Upstream `use_download`/`download_path` is dead code (computed, never read) — dropped. |
| run.py | `scripts/run_batch.py` | python 3.11 + pandas 3.0.5 | Batch runner ported: metadata validation and SRA checks (multi-SRR values split on the workflow's `[config] srr_separator`, default comma); drives `oxo-flow run … metadata=… db_id=… -j N -r 3` per metadata file (upstream `--restart-times 3`); moves files to `finished/`/`failed/`; bark/feishu via notify.py; summary stats; exits nonzero when any task fails. `--cores` default 79 like upstream; `--profile` maps to upstream `--executor_profile_path`; `--unlock`/`--rerun-incomplete`/`--latency-wait` are native oxo-flow checkpoint semantics — nothing to do. |
| slurm/config.yaml | `profiles/slurm.toml` ([cluster]) | — | Ported: `executor: slurm` → `backend = "slurm"`, `jobs: 100` → `max_submitted = 100`, `runtime=120` → `walltime = "2h"`. Upstream set-threads/set-resources live in the workflow's per-rule resources; the cluster-only align mem bump (64000) is not expressible in a profile, so the pinned 10G applies on the cluster too. Opt-in: `oxo-flow run main.oxoflow --profile slurm`. |
| config.yaml bark/feishu | `scripts/notify.py` | python 3.11 | Notification helpers ported: `feishu_notification` verbatim from upstream `scripts/utilize.py`; `bark_notification` fixed — the upstream function is a silent no-op (assigns `base_url`, never sends), the port implements the intended GET `{api}/oxo-flow/{contents}`. Notification failures exit 1 but never change a run's outcome (run_batch.py). |
| scripts/update_json.py | `scripts/update_json.py` (verbatim) | python 3.11 | Copied byte-identical — external-orchestration `file_dict.json` tracker; no caller in either workflow, same as upstream. |
| pigz_threads config key | dropped | — | The upstream pigz pipe is commented out (merge rules use plain `cat`) — no behavior lost. |

## Source

Ported from **[xuzhougeng/auto_sra_rnaseq_pipeline](https://github.com/xuzhougeng/auto_sra_rnaseq_pipeline)**, main HEAD commit `923b9e98669a02d7b63ac8743e7ed960f3d0a86e` (2025-09-19). The upstream repository declares no license (no LICENSE file). Created 2026-08-15; this workflow **may lag upstream releases**. Attribution in `NOTICE.md`.

If this workflow helps your research, please cite the upstream project's
reference: Guo S, Xu Z, Dong X, et al. GPSAdb: a comprehensive web resource
for interactive exploration of genetic perturbation RNA-seq datasets.
*Nucleic Acids Research*, 51(D1):D964–D968, 2023. https://doi.org/10.1093/nar/gkac1066

## Test

```bash
# Needs oxo-flow on PATH (or OXO=/path/to/oxo-flow) and Python 3.11 + pandas 3.0.5
bash test/run.sh
```

`test/run.sh` runs validate/lint/dry-run for both entry points and the
executed runtime suite (`test/test_*.py`). The suite exercises the metadata
scripts, rule shells under `/bin/sh` and `/bin/dash`, failure injection and
rerun paths, the paired/single branches of both workflows, the ENCODE path,
mail delivery via a fake SMTP boundary, DGE cleanup ordering, dump
concurrency (`max <= 2` across two rule instances), the shipped-default
metadata/db_id/sample-group contract (including an engine run through
`combine_count` with the default config), STAR alignment concurrency
(`limit_align = 2`), batch-runner `srr_separator` handling and
failure exit codes, and real-engine runs with shell-metacharacter
srr_separator values (`;`, `|`) through both paired and single-end branches,
using minimal deterministic fixtures and boundary stubs. Whitespace
robustness is covered by a static placeholder-quoting guard (with mutation
self-tests), direct spaced-path script tests for `combine_count.py` and
`clean_encode.py`, and a full real-engine `main.oxoflow` run whose metadata,
SRA root, reference files, output directory and mail files all contain
spaces. Recovery tests include an env-realistic harness (each merge rule runs with a
PATH built from its declared conda env spec: `download` has `fasterq-dump`,
`count` does not) and concurrent paired R1/R2 recovery through the sample
lock. Engine integration runs when `oxo-flow` is available. CI installs the
same pandas pin and runs the whole suite with the latest engine release.

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community.

## Community

https://oxo-flow-community.github.io/
