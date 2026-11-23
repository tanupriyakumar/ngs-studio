# Pipeline inventory (PRD Phase 0)

Status: **draft, awaiting the project owner's approval.** No GUI code is to be written against this until it is approved.
Written 2026-11-22 from the code as it stands in `/scratch/tpo5201/ngsflow` and the legacy scripts in `/scratch/tpo5201/GMCF3812QC`.

## 0. Decisions from the project owner (2026-11-22)

| Question | Decision |
|---|---|
| Front end | Build the PRD's browser GUI (web server in its own Slurm job, launcher, token, SSH tunnel). This reverses the 2026-11-21 removal of the earlier web UI. |
| Engine | **ngsflow**. It is wrapped, not rewritten. |
| Reading frame for report 4 | The first base of the read after adapter trimming is codon position 1. |
| Readout in v1 | The four required reports plus the read funnel. The funnel must state how many read pairs PEAR merged and how many reads had the adapters found by cutadapt. No enrichment or stability model is required for v1. |

Still open (do not block Phase 1): where the shared install lives and who maintains it; whether results are private or shared with the project group by default; who reviews lesson content; Research Computing's confirmation that a job may call `sbatch` from a compute node and that port forwarding from a login node is acceptable.

## 1. What "the existing code" is

There are two generations of the analysis. The owner has confirmed that **ngsflow is the engine** (section 0).

| | Legacy scripts | ngsflow |
|---|---|---|
| Where | `GMCF3812QC/slurm.sh`, `NGS_MegaSpy_Processing.sh`, `seqkit_to_counts.py`, `SpyCatcher_generating_counts.ipynb`; `/scratch/tpo5201/bcl_convert*.sh` | `/scratch/tpo5201/ngsflow/ngsflow/` (2,970 lines of Python, standard library + PyYAML) |
| How it is run | Edit paths, adapters, array range and account in each script, then `sbatch` each one by hand; rename outputs by hand; analyze in a notebook | One `project.yaml`; `ngsflow run` submits a dependent Slurm job chain. Front ends: CLI, code notebook, Jupyter widget app |
| Steps | bcl-convert, PEAR, cutadapt, `seqkit fq2fa`, count exact library matches | prepare, read check, PEAR/paired/R1-only + cutadapt, count, summary + HTML QC report, enrichment |
| Version control | none | none (**not a git repository yet**; the PRD's `run.json` needs a commit hash) |

**Equivalence already measured** (GMCF3812QC, 25 samples, 2026-11-21): ngsflow reproduces the legacy counts with identical counts on 99.96 to 99.99% of shared variants (A1: 108,539 shared, 48 only in legacy, 409 only in ngsflow). The small difference comes from the cutadapt settings: legacy used `-e 0.20` without `--discard-untrimmed`; ngsflow uses `-e 0.1`, a minimum overlap, and discards untrimmed reads.

## 2. Entry points (ngsflow)

All heavy work runs through `python -m ngsflow.worker <project.yaml> <stage> [array index]` inside Slurm jobs written by `ngsflow/slurm.py`.

| Stage | Entry point | Inputs | Outputs (under `<project>/ngsflow_out/`) | Parallelism |
|---|---|---|---|---|
| bcl_convert (optional) | `bcl-convert` 4.3.6, command built in `cli.py` | run folder, SampleSheet | `<project>/fastq/*.fastq.gz`, `Reports/`, `Logs/` | 1 job |
| prepare | `worker.prepare` | FASTQ folder or `samples.csv` | `samples.tsv` (id, R1, R2, adapter set) | 1 job |
| check | `worker.check` | first 20,000 reads of up to 3 samples per adapter set | `check/check.json`, `check/check.txt`: merge %, flank-found %, library-match %, suggested flanks. Non-zero exit blocks later stages | 1 job |
| merge | `worker.merge` | R1, R2 per sample | `cutadapt/<id>.fastq` (or `_R1/_R2` in paired mode), `pear/<id>.log`, `qc/<id>.merge.json` | array, 1 task per sample |
| count | `worker.count` | trimmed reads, library CSV(s) | `counts/<id>.csv` (dna-seq, count, library_id), `qc/<id>.count.json` | array, 1 task per sample |
| summary | `worker.summary` + `report.build` | all per-sample counts and QC | `qc_summary.tsv`, `count_matrix.csv`, `variant_ids.csv`, `renamed_counts/`, `report.html` | 1 job |
| enrich (on request) | `worker.enrich` | `count_matrix.csv`, reference sample, samples to compare | `enrichment/<tag>.csv`, `_top100.csv`, `.png` | 1 job |

Stages are chained with `--dependency=afterok`. Job IDs are recorded in `ngsflow_out/jobs.json`.

## 3. Parameters

Per adapter set (stored in `<project>/adapters.json`, copied into `project.yaml`):

| Parameter | Type | Default | Meaning |
|---|---|---|---|
| `five_prime_flank`, `three_prime_flank` | DNA | none | Adapters cutadapt removes (linked adapter `5'...3'`) |
| `mode` | pear / paired / r1_only | pear | Merge overlapping pairs; or count insert start (R1) + end (R2); or R1 only |
| `either_orientation` | bool | true | cutadapt `--revcomp` |
| `error_rate` | 0 to 0.3 | 0.1 | cutadapt `-e` |
| `keep_5p`, `keep_3p` | int | 80 / 80 | Bases kept from each end in paired mode |
| `read_trim_start`, `read_trim_end` | int | 0 / 0 | Extra bases removed from reads after cutadapt |
| `libraries[]` | list | required | `path`, `seq_col` (name or number), `id_col`, and the library region: adapters (default), `strip_5p`/`strip_3p`, or `trim_start`/`trim_end` |

Project level: `slurm.account` (required, no default), `slurm.partition`, per-stage `cpus`/`mem`/`time`, `count.min_count`, `check.reads`, tool paths.

Presets shipped: **Standard adapter set** (`TCGGCTTCGCATACG` / `CACGAGGGTGGAGGT`, PEAR, Lib2 split1 + split2_with_standard) and **SpyCatcher03_DMS** (`GATATGACCACGGAGGAGGAC` / `GGTGAGGCGACCGAGGGTGAC`, library added per project).

## 4. Dependencies

| Tool | Version | Where today | Problem for a shared install |
|---|---|---|---|
| Python | 3.10.12 | `/hpc/software/mamba/23.1.0/bin/python3` | PyYAML comes from one user's `~/.local` |
| PEAR | 0.9.11 | `/home/tpo5201/p30802/Cydney/pear-0.9.11-linux-x86_64/bin/pear` | Personal folder inside p30802 |
| cutadapt | 4.2 | `/home/tpo5201/.local/bin/cutadapt` | One user's home |
| bcl-convert | 4.3.6 | `/software/bcl-convert/4.3.6/` | fine |
| pandas, numpy, matplotlib | 2.3.3 / 2.2.6 / 3.10.9 | mamba base (enrich stage only) | fine |
| Libraries (reference CSVs) | n/a | `/projects/p30802/Tanu/SpyCatcher_Lib2_DNAworks/` | readable by p30802 members only |

There is no pinned environment or lock file yet. The PRD requires one.

## 5. Measured runtime and memory (Quest, 2026-11-21, account p32553)

| Stage | Dataset | CPUs | Elapsed | Peak memory |
|---|---|---|---|---|
| bcl_convert | run 261105 (125M clusters, 47 samples) | 8 | 1 min 49 s | 21.0 GB |
| check | GMCF3812QC | 4 | 23 s | 0.6 GB |
| merge | GMCF3812QC, per sample (median 166k pairs, max 2.1M) | 8 | median 12 s, max 1 min 56 s | 0.24 GB |
| merge | E9 deep sample (158.7M pairs) | 8 | 2 h 39 min | 0.25 GB |
| count | GMCF3812QC, per sample | 1 | median 11 s, max 27 s | 1.2 GB |
| count | E9 deep sample (158M reads, 37.5M unique) | 1 | 11 min | 14.3 GB |
| summary | GMCF3812QC (830k variants x 25 samples) | 1 | 30 s | 1.4 GB |
| enrich | GMCF3812QC, 8 vs 1 | 1 | 12 s | 1.0 GB |

Count memory scales with the number of unique sequences; merge time scales with read pairs (about 1M pairs per minute on 8 CPUs).

## 6. Gaps against the PRD

| PRD item | State today |
|---|---|
| Browser GUI (FastAPI in a Slurm job, SSH tunnel, token) | Not present; to be built (section 0). A stdlib web server of this shape was built and removed on 2026-11-21. FastAPI is not installed in any shared environment yet. |
| `pipeline.yaml` manifest driving the forms | Not present (a first draft accompanies this file). Stages are hard-coded in `cli.py`. |
| Login-node guard (`SLURM_JOB_ID`, hostname) | Not present. The worker would run if called directly. |
| Single `slurm.py` submission module | Present. |
| Resume from failed step, cancel run, retry with more memory | Partial: `--stages` reruns chosen stages; no cancel, no automatic retry. |
| QC step with per-sample verdict | Present (read check + report cards), but no base-quality (Phred) QC and no quality filter. |
| Report 1 combined counts in library order, zeros included | Not present. `count_matrix.csv` holds only observed variants, sorted by sequence. |
| Report 2 percent matching | Numbers present in `qc_summary.tsv`; no plot, no numerator/denominator export. |
| Report 3 read lengths, matched vs unmatched | Not present. Unmatched reads are not kept. |
| Report 4 unmatched reads translated, percent synonymous | Not present. |
| Read funnel (raw, trimmed, merged, matched, counted) | Numbers mostly present in QC JSON; no plot. |
| `run.json` (checksums, git commit, env lock) | Not present. `jobs.json` holds job IDs only. |
| Teaching popups, lessons, glossary | Not present. |
| Automated tests | None. All testing so far was manual. |
| Plain-language errors | Present for setup problems; not yet for Slurm failures (out of memory, time limit). |
| Normalization / assay readout | Only a simple log2 CPM ratio (enrich). No stability-score or round-based model. |

## 7. Known issues to report (not fixed silently)

1. Paired mode and per-adapter-set checks have only been tested on synthetic reads and by dry run, never on a full real run.
2. Run 261105 (2x151) merges at 0.3 to 4% with PEAR: those amplicons do not overlap, so they need paired mode.
3. The enrichment readout is noise at QC-run depth (about 160k reads per sample over a library of more than 500k designs).
4. Resource estimates in `resources.py` are rough; section 5 above is the first real calibration data.

## 8. Design decisions from the wizard mock-ups (owner, 2026-11-22)

Design canvas: https://claude.ai/artifact/V4YrRUHf8zjHXkT5QQrJhL . To be built in Phase 3 (wizard):

1. **Several libraries per experiment.** Each sample is matched against **exactly one** library; the wizard must refuse a sample assigned to two. All libraries' samples run in one job chain.
2. **Library adapters, two options:** (a) "Library sequences have adapters": detect the start/end sequence common to every sequence across all libraries, or type them; cut from the front and the back of every library sequence. (b) "Library sequences are without adapters": use each sequence as it is.
3. Engine gaps for this: `library.detect_ends` works on one file at a time (needs an across-libraries version), and libraries are attached to adapter sets rather than assigned per sample.
4. Look: dark background #023047, highlights #FFB703 and #FB8500, name "cDNA Display NGS Studio", cat mascot, walking animals strip.
5. **Report 2 carries two different numbers, shown and explained separately** (owner, 2026-11-22):
   - *Percent matching* = reads that match a library sequence / all reads after PEAR and cutadapt. Answers "how much of the sequencing is our library?"
   - *Library coverage* = library sequences seen at least once / sequences in the library. Answers "how much of our library do we see in the sequencing?" Reported per sample, per library, and pooled across the samples of a library.
   The engine already records both ingredients per sample in `qc/<id>.count.json` (`<lib>_reads`, `reads_after_cutadapt`, `<lib>_unique_seen`, `<lib>_size`); only the pooled coverage and the display are missing.
6. **seqkit is described, not run** (owner, 2026-11-22). The user-facing pipeline is explained as PEAR -> cutadapt -> seqkit -> matching counts (`stages:` in pipeline.yaml). The tool does not call seqkit: the counting step reads sequences straight from the trimmed FASTQ, with counts validated byte-identical to the old seqkit-based scripts.
