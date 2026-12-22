# oxo-flow-auto-sra-rnaseq-pipeline — SRA-powered RNA-seq: .sra archives to differential expression

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-auto-sra-rnaseq-pipeline-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-auto-sra-rnaseq-pipeline-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-auto-sra-rnaseq-pipeline-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-auto-sra-rnaseq-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-auto-sra-rnaseq-pipeline/actions/workflows/ci.yml)

> ⇄ Port of [`xuzhougeng/auto_sra_rnaseq_pipeline`](https://github.com/xuzhougeng/auto_sra_rnaseq_pipeline) @ `923b9e9`
> — same tools and pinned versions; see the [Fidelity](#fidelity) table for the
> documented deviations and fixes. Part of the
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

Tested with **oxo-flow v0.38.0**, which is pinned (versioned asset + SHA-256)
in CI and in the install command below; both entry points declare
`min_version = 0.38.0`. Single-end routing uses wildcard-scoped `when`
predicates and sample-group metadata that require >= 0.15.0; older engines
are not supported for this port. The optional success email is sent in-rule
by `scripts/send_mail.py` (Python stdlib SMTP); the upstream failure-email
hook is not declared (see [Cluster mode](#cluster-mode) and Fidelity).

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.38.0/oxo-flow-v0.38.0-x86_64-unknown-linux-gnu.tar.gz
echo "a8896481d03e1145925c1c3b58676ca8a3015d6ee657ff661d0b9ce9180cd84e  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
oxo-flow --version   # expect 0.38.0
```

Alternative: `conda install -c bioconda oxo-flow-cli` — at the time of writing
the bioconda package resolves to 0.37.0, below this workflow's
`min_version = 0.38.0` floor, so use the pinned release binary above until
0.38.0 is published on bioconda (verify `oxo-flow --version` is >= 0.38.0;
other platform binaries are on the releases page).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-auto-sra-rnaseq-pipeline.git
cd oxo-flow-auto-sra-rnaseq-pipeline
```

The default working directory is the directory containing the workflow file
(`main.oxoflow` / `main_encode.oxoflow`), not the shell's current directory.
Relative config paths (`metadata`, `sra_data_path`, `index`, `GTF`), rule
scripts and output folders (`00_raw_data/` ... `05_DGE_analysis/`, `log/`,
`benchmark/`) resolve against that directory, and the default checkpoint is
`.oxo-flow/checkpoint.json` there.

`-d DIR` / `--workdir DIR` changes the rule execution working directory and
the output root: relative config paths (`metadata`, `sra_data_path`, `index`,
`GTF`) and relative outputs resolve against `DIR`, and the default checkpoint
becomes `DIR/.oxo-flow/checkpoint.json`. Relative workflow/script paths still
resolve against the workflow file's directory. Use `--checkpoint PATH` to set
only the checkpoint path. To run from elsewhere, invoke the workflow by
absolute path and pass absolute paths for `metadata`, `sra_data_path`,
`index`, and `GTF` (or use `-d` to choose the output/execution directory and
resolve relative config paths against it).

### 3. Requirements

- **Reference data**: a STAR index directory (`config.index`, e.g.
  `/data/reference/genome/GRCh38/STAR`) and a GTF matching the STAR index
  (`config.GTF`). `config.effective_genome_size` defaults to the upstream
  human GRCh38 value `2913022398` used by `bamCoverage`; override it for
  non-human references. `main_encode.oxoflow` ships with GRCh38 paths as
  placeholders — replace both with an index/GTF **matching your metadata's
  organism** before running (the bundled metadata fixtures are human MCF7
  entries — `ARID1A`/`TP53` — with example accessions and no reads). DGE
  additionally expects Ensembl `ENSG` gene IDs (`scripts/DESeq2_diff.R`); see
  Troubleshooting for non-human references.
- **Input data**:
  - Pre-downloaded SRA archives at `<sra_data_path>/<SRR>/<SRR>.sra`
    (default `sra/<SRR>/<SRR>.sra`). The repository ships example metadata
    only — **no `.sra` archives** — so download/stage the real archives for
    the SRRs in your metadata before a real run.
  - A tab-separated metadata file (one row per sample) with the columns
    **required by the scripts**:

    | Column | Required by | Meaning |
    |---|---|---|
    | `GSM` | sample fan-out, merges, count matrix, DGE | Sample ID; must match `[[sample_groups]]` samples and is used as the expression-matrix column name. |
    | `SRR` | `get_sra`, `sra_dump`, merges | SRA run accession(s); join multiple runs for one sample with `srr_separator` (default `,`). |
    | `paired` | routing and merge checks | `PAIRED` or `SINGLE`; must match the sample group (`cohort` = PAIRED, `single` = SINGLE). |
    | `group` | DESeq2 design | Experimental group; the DESeq2 contrast is `treat` vs `control`, so both values must be present. |
    | `GSE` | `run_batch.py` metadata validation (batch mode) | Study accession. `scripts/run_batch.py` (upstream `validate_metadata_file`) rejects metadata files missing this column before any run starts; the direct `oxo-flow run` path does not consume it. |

    Upstream metadata has these 12 columns:
    `Dataset GSE GSM gene method celline group group_name type platform SRR paired`.
    Extra columns are carried into the DGE metadata table. Example row
    (tab-separated):

    ```text
    Dataset	GSE	GSM	gene	method	celline	group	group_name	type	platform	SRR	paired
    D21122_ARID1A	GSE140186	GSM4156339	ARID1A	ko	MCF7	treat	Sample_MCF7_sg1_SMARCB1_1	SRA	GPL11154	SRR10425939	PAIRED
    ```

    Two runs for one sample are joined in `SRR` as `SRR10425939,SRR10425940`
    (or with your chosen `srr_separator`). The shipped default metadata is
    `test/fixtures/metadata/D21122_6sample.txt` (`db_id = "D21122_6sample"`).
- **Compute**: up to 20 threads / 10 GB per rule (`align_and_count`), at
  most 2 concurrent STAR alignments (`limit_align = { max = 2 }`, 1 unit
  per align rule), 8 threads (`data_clean_pair`), 10 (`bamtobw`), 4
  (`build_bam_index`); `align_and_count` has a 24 h time limit and
  `sra_dump` 1 h. Total memory/threads are bounded by the per-rule values
  and the resource-group caps.
- **Tools**: conda environments with pinned versions — see `envs/`
  (`align`, `preprocess`, `download`, `count`, `deseq2`). oxo-flow sets up
  each environment automatically on first run, so `conda` or `mamba` must be
  available. `sra_dump` and the three merge rules run in the `download` env
  because merge resume recovery may invoke `fasterq-dump`; `get_sra` and
  `combine_count` use `count`.

## Usage

### Bundled example (fetch .sra archives first)

```bash
# 1. Download/stage the archives referenced by the shipped metadata:
#    sra/<SRR>/<SRR>.sra for each SRR in test/fixtures/metadata/D21122_6sample.txt
# 2. Validate and preview, then run from the repository root:
oxo-flow validate main.oxoflow
oxo-flow dry-run main.oxoflow
oxo-flow run main.oxoflow -j 8
```

### Running on your own data

```bash
# 1. Stage archives at <sra_data_path>/<SRR>/<SRR>.sra (e.g. sra/SRR123/SRR123.sra).
# 2. Put a metadata TSV at metadata/my_cohort.txt (schema and example above).
#    Keep db_id equal to the metadata file stem: my_cohort.txt -> db_id = "my_cohort".
# 3. Edit main.oxoflow [config]: metadata, db_id, sra_data_path, index, GTF,
#    effective_genome_size (and any other keys in the table below).
# 4. Edit [[sample_groups]] in main.oxoflow to list your metadata GSM values:
#      [[sample_groups]]
#      name = "cohort"
#      samples = ["GSM4156339", "GSM4156340"]
#      metadata = { paired = "PAIRED" }
#    Put SINGLE samples in the "single" group (metadata = { paired = "SINGLE" }).
# 5. Validate, preview and run (scalar keys can also be overridden on the CLI):
oxo-flow validate main.oxoflow
oxo-flow dry-run main.oxoflow
oxo-flow run main.oxoflow -j 8
```

The same overrides can be passed without editing paths, for example:
`oxo-flow run main.oxoflow -j 8 metadata=metadata/my_cohort.txt db_id=my_cohort sra_data_path=/data/sra index=/data/GRCh38/STAR GTF=/data/GRCh38/genes.gtf`.
Command flags such as `-j`, `-d` and `--profile` must come **before** the
`KEY=VALUE` overrides (oxo-flow 0.38.0 rejects a flag placed after a positional
override). `[[sample_groups]]` samples are a structural part of the workflow
and must be edited in `main.oxoflow`.

### Configuration defaults and units

`main.oxoflow` `[config]` (the ENCODE entry point `main_encode.oxoflow` has
the reference/common/email keys; it has no `sra_data_path`, `srr_separator`,
`bark`, or `feishu`):

| Key | Default | Meaning / unit |
|---|---|---|
| `index` | `/data/reference/genome/GRCh38/STAR` | STAR index directory (human placeholder; replace for your reference). |
| `GTF` | `/data/reference/genome/GRCh38/Homo_sapiens.GRCh38.95.sort.gtf` | GTF matching the STAR index and annotation (replace for your reference). |
| `effective_genome_size` | `"2913022398"` | Effective genome size in **bp** for `bamCoverage --normalizeUsing BPM` (human GRCh38; override for other genomes). |
| `metadata` | `test/fixtures/metadata/D21122_6sample.txt` | Tab-separated metadata TSV path. |
| `sra_data_path` | `sra` | Directory holding pre-downloaded archives at `<SRR>/<SRR>.sra`. |
| `srr_separator` | `,` | Separator for multiple SRRs in the `SRR` column (single-quoted on command lines, so characters such as `;` and `\|` work literally). |
| `db_id` | `D21122_6sample` | Must equal the metadata file stem (`.txt` removed); names `03_merged_counts/{db_id}.tsv` and `05_DGE_analysis/{db_id}.Rds`. |
| `mail` / `sender` / `sender_password_file` / `mail_to` | `false` / `""` / `""` / `""` | Optional success email; `sender_password_file` is a host-side `0600` file whose contents are never in config or on a command line — the rule shell passes only the path, via `--password-file`, to `send_mail.py`. |
| `bark` / `bark_api` / `feishu` / `feishu_api` | `false` / `""` / `false` / `""` | Optional batch-runner notifications (`scripts/run_batch.py`). |
| `[defaults] threads` | `1` | Per-rule default; specific rules override (fastp 8, bamtobw 10, build_bam_index 4, STAR 20). |
| `[resource_groups] limit_merge`, `limit_dump`, `limit_align` | `max = 2` each | Maximum concurrent merge / `sra_dump` / STAR alignment instances (each rule claims 1 unit). |
| STAR resources | `threads = 20`, `memory = "10G"`, `time_limit = "24h"` | Per-alignment limits (`sra_dump` has `time_limit = "1h"`). |

### Outputs

By default outputs are written under the workflow file's directory (the
default working directory); `-d` / `--workdir` writes them under that
directory instead. Relative paths below are under that working directory:

```text
00_raw_data/                      merged raw FASTQ from all SRRs (persists after success; ENCODE input FASTQs also live here)
01_clean_data/                    fastp-trimmed FASTQ (persists after success)
02_read_align/                    STAR BAM + .bai and *_ReadsPerGene.out.tab (removed automatically after a successful DGE; kept on DGE failure)
03_merged_counts/{db_id}.tsv      merged gene-count matrix across samples
04_bigwig/{sample}.bw             BPM-normalized bigWig signal tracks
05_DGE_analysis/{db_id}.Rds       R object: exprSet + metadata + diffResults (DESeq2 + ashr)
log/{sample}_fastp.log|.json|.html
log/{sample}_Log.final.out        STAR alignment summary log
benchmark/STAR/                   created by STAR rules; empty with oxo-flow 0.38.0 (timings are in .oxo-flow/checkpoint.json)
.oxo-flow/checkpoint.json         checkpoint, including per-rule benchmarks timings
```

`03_merged_counts/{db_id}.tsv` and `05_DGE_analysis/{db_id}.Rds` are the main
results; `04_bigwig/*.bw` are for genome-browser inspection. Among the numbered
output directories, only `02_read_align/` is removed automatically after a
successful `DGE_analysis` (it is kept on DGE failure). `00_raw_data/` and
`01_clean_data/` are intermediates but **persist after a successful run** with
oxo-flow 0.38.0 — the workflow's `temp_output` declarations are not pruned by
this engine — so remove them manually if disk space matters. For the ENCODE
entry point, `00_raw_data/` also holds your pre-downloaded input FASTQs and is
never removed.

STAR rule timings are recorded in the checkpoint under `benchmarks`
(`wall_time_secs`, `max_memory_mb`). oxo-flow 0.38.0 does not materialize
files for wildcard `benchmark = "benchmark/STAR/{sample}.tsv"` paths, so no
per-sample benchmark TSV is written there. Optional success email is
best-effort when `mail=true`.

### Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `get_sra` / `sra_dump` reports a missing SRA file | Stage every SRR from the metadata at `<sra_data_path>/<SRR>/<SRR>.sra`; multi-SRR rows must use `srr_separator`. |
| `combine_count` exits with a `db_id mismatch` error | Set `db_id` to the metadata file name stem without `.txt` (e.g. `my_cohort.txt` -> `my_cohort`). |
| Samples are missing from the plan or `merge_reads.py`/`dump_sra.py` reports `sample <sample> not found in metadata` | `[[sample_groups]]` `samples` must exactly match the metadata `GSM` column (not `group_name`). |
| `merge_reads.py` reports a `paired`/group mismatch (or `dump_sra.py` recovery rejects `paired` metadata) | Metadata `paired` must be `PAIRED` or `SINGLE`; put PAIRED samples in the `cohort` group and SINGLE samples in the `single` group. |
| STAR fails to find or read the genome index/GTF | Set `index`/`GTF` to matching paths; the shipped defaults are GRCh38 placeholders. The workflow requires a **pre-built** STAR index and does not run `genomeGenerate` or build/scale an index for you. Build the index separately (e.g. `STAR --runMode genomeGenerate ...`, choosing `--genomeSAindexNbases` for small genomes) from the matching GTF/FASTA, and for non-human genomes also set `effective_genome_size`. |
| DGE fails with `ENSG filter kept 0 of ...` | `DESeq2_diff.R` expects human Ensembl `ENSG` gene IDs from your GTF/index. Use a matching human annotation, or adapt/remove the ENSG filter for another organism. |
| DGE fails on the design/contrast | The metadata `group` column must contain both `treat` and `control` values (the contrast is `treat` vs `control`). |
| ENCODE run cannot find FASTQ input or reports `.fastq.gz.fastq.gz` | `R1_file_accession`/`R2_file_accession` must be bare stems (no `.fastq.gz` suffix); place `00_raw_data/<accession>.fastq.gz`, leave `R2_file_accession` empty for `single-ended`. |
| Conda environment creation or tool not found | Keep `conda` or `mamba` on `PATH`; environments are created from the pinned `envs/*.yaml` specs on first run. |
| Success email not sent | Check `mail=true`, `sender`, `mail_to`, and a `0600` `sender_password_file` containing only the password; SMTP/network failures are best-effort and reported without the secret. |

### Optional success email (no secrets in config or argv)

Set `mail = true`, `sender`, `mail_to`, and point `sender_password_file` at
a host-side file containing the SMTP password with `0600` permissions
(group or world access is rejected; the password contents are never in
config or on a command line — the shell passes only the file's path to
`send_mail.py`, via `--password-file`). The DGE shell invokes
`send_mail.py` with the file path only; SMTP,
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
`R1_file_accession`, `R2_file_accession`, `runtype` …):

1. Place pre-downloaded FASTQs at `00_raw_data/<accession>.fastq.gz`. The
   `R1_file_accession`/`R2_file_accession` values must be **bare file stems
   without the `.fastq.gz` suffix** — `scripts/clean_encode.py` looks for
   `00_raw_data/<accession>.fastq.gz` and appends the extension itself (a
   value like `DRR392088_1.fastq.gz` fails with
   `input FASTQ not found: 00_raw_data/DRR392088_1.fastq.gz.fastq.gz`).
   Leave `R2_file_accession` empty for single-ended rows. The shipped
   `test/fixtures/metadata/ENCODE_example.txt` uses placeholder accessions.
2. Edit `main_encode.oxoflow`: set `[config]` `metadata`, `db_id` (metadata
   file stem), `index`, `GTF` and `effective_genome_size`; keep its
   `[[sample_groups]]` (`paired`/`single`) in sync with the metadata `sample`
   and `runtype` columns (`paired-ended` in `paired`, `single-ended` in
   `single`).
3. Validate and run the second entry point:

```bash
oxo-flow validate main_encode.oxoflow
oxo-flow dry-run main_encode.oxoflow
oxo-flow run main_encode.oxoflow -j 8
```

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
they run on compute nodes like the rest of the workflow. oxo-flow 0.36+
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
| align_and_count | `align_and_count` | star 2.7.11b | Command byte-identical (flags, `--outFileNamePrefix`, `--limitBAMsortRAM $((10000 * 1000000))`, `--quantMode GeneCounts`, `--outTmpKeep None`, `mv …_Log.final.out` to log), wrapped in strict shell with stale/partial output cleanup and non-empty assertions. Threads 20 (upstream `star_threads` baked in); gated to PAIRED samples. Concurrency is capped at 2 concurrent STARs in both entry points (`limit_align = { max = 2 }`, 1 unit claimed per align rule; 2 × 20 threads avoids oversubscribing a shared host). The attempt-based memory escalation lambda (`10000` first attempt, `60000*(attempt-1)` after) is not expressible — the port pins the first-attempt value (`resources.memory = "10G"`). star bumped 2.7.1a → 2.7.11b: the 2019-era binary can stall on modern hosts. |
| build_bam_index | `build_bam_index` | samtools 1.22 | `samtools index -@ 4 {input}` identical; strict shell clears a stale `.bai` first, removes it on failure, and asserts a non-empty index. samtools 1.22 pinned (1.24's htslib conflicts with star 2.7.11b; tested together). |
| bamtobw | `bamtobw` | deeptools 3.5.6 | Same arguments (`-p 10 --binSize 50 --effectiveGenomeSize <config> --normalizeUsing BPM -b … -o 04_bigwig/{sample}.bw`) with `--effectiveGenomeSize {config.effective_genome_size}`; default `2913022398` is the upstream human GRCh38 value, override for non-human references. Strict shell with stale/partial cleanup and non-empty assertion. Upstream does not pin deeptools; resolved from bioconda on 2026-08-15. |
| combine_count | `combine_count` | python 3.11 + pandas 3.0.5 | run: block ported verbatim to `scripts/combine_count.py` (same merge order and column renaming); per-sample counts gathered via `expand_inputs` over the sample list (the DAG/freshness edge) and passed to the script as `--counts-dir 02_read_align --samples-list "{config.samples_list}"` inside a POSIX shell rule whose path placeholders are double-quoted, so metadata/SRA/output paths containing whitespace stay one argv element; the script also keeps `--counts` for direct callers. Adds a fail-fast check that `[config] db_id` matches the metadata file name (upstream derives DB_ID at load time). Upstream runs in the snakemake base env (`snakemake==8.16 pandas`); snakemake itself is not needed — oxo-flow is the orchestrator. |
| DGE_analysis | `DGE_analysis` | R 4.3.2, DESeq2 1.42.0, ashr 2.2.63, data.table 1.17.8 | `scripts/DESeq2_diff.R` ported verbatim (design `~group`, contrast `treat`/`control`, `lfcShrink(type="ashr")`, saves exprSet + metadata + diffResults to the .Rds path). `depends_on = ["bamtobw", "build_bam_index"]` ensures every 02_read_align BAM consumer has finished before terminal cleanup. Strict shell clears a stale Rds, removes partial output on Rscript failure, and keeps 02_read_align if analysis fails. Env pins from the upstream Dockerfile (r432 env); r-data.table 1.17.8 pinned (1.18.4 requires r-base >= 4.4 and cannot solve with the pinned r-base 4.3.2); python added for the on_success mail hook. |
| onsuccess | `DGE_analysis` shell (in-rule) | shell + smtplib | Upstream workflow-level `onsuccess` (`rm -rf 02_read_align` + optional email) runs at the end of the final rule's shell: after Rscript succeeds and all bamtobw/build_bam_index instances are complete, `rm -rf -- 02_read_align` cleans the align intermediates and, when `mail = true`, `scripts/send_mail.py` sends the success email best-effort. The SMTP password contents are never in config or on a command line: the shell passes the host-side `0600` `sender_password_file` path to `send_mail.py` via `--password-file` and the script reads the file (group/world access rejected); SMTP/OSError/timeout failures are printed without the secret and exit 0, while missing/insecure credentials fail closed (no `\|\| true` masking). Upstream `client.quit()` NameError fixed. `mail` defaults false, as upstream. Implemented in-rule rather than as `on_success` because engine 0.36 rejects lifecycle hooks on the Slurm cluster path (Traitome/oxo-flow#1599). |
| onerror | not declared (upstream failure email) | — | The upstream workflow-level `onerror` failure email is not declared because engine 0.36 rejects `[workflow] on_error` hooks on the Slurm cluster path (Traitome/oxo-flow#1599); `mail` defaults false (no-op upstream by default). The login-side batch runner's bark/feishu notifications (`scripts/notify.py`) remain available. Restore the hook once the engine supports cluster lifecycle hooks. |
| Snakefile_ENCODE | `main_encode.oxoflow` (8 rules) | fastp 1.3.6, star 2.7.11b, samtools 1.22, deeptools 3.5.6, R 4.3.2 | Ported entry point: ENCODE metadata columns (`R1_file_accession`/`R2_file_accession`/`runtype`), `scripts/DESeq2_diff_encode.R` copied verbatim, pre-downloaded FASTQ inputs. `get_raw_data` input function → `scripts/clean_encode.py`: same fastp flags but invoked as an argv list with `subprocess.run` (no `shell=True`, no `&>`; identifiers validated; explicit stdout/stderr log redirection; stale/partial outputs removed and non-empty outputs validated). The shipped `ENCODE_example.txt` fixture is comment-free so pandas reads it directly. Two upstream latent bugs fixed (documented deviations): `data_clean_pair` IndexErrors on single-ended samples, and `align_and_count` declares fixed r1/r2 inputs — both split into paired/single rules gated by `runtype`. DGE terminal cleanup is ordered after all BAM consumers as in the main workflow. Upstream `use_download`/`download_path` is dead code (computed, never read) — dropped. |
| run.py | `scripts/run_batch.py` | python 3.11 + pandas 3.0.5 | Batch runner ported: metadata validation and SRA checks (multi-SRR values split on the workflow's `[config] srr_separator`, default comma); drives `oxo-flow run <workflow> -j N -r 3 metadata=… db_id=…` per metadata file (upstream `--restart-times 3`); moves files to `finished/`/`failed/`; bark/feishu via notify.py; summary stats; exits nonzero when any task fails. `--cores` default 79 like upstream; `--profile` maps to upstream `--executor_profile_path`; `--unlock`/`--rerun-incomplete`/`--latency-wait` are native oxo-flow checkpoint semantics — nothing to do. |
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
same pandas pin and runs the whole suite with the pinned engine release (v0.38.0).

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community.

## Community

https://oxo-flow-community.github.io/
