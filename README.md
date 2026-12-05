<p align="center">
  <img src="docs/banner.svg" alt="cDNA Display NGS Studio: from sequencing reads to counts, plots and a report, in your browser" width="100%">
</p>

<p align="center">
  <b>A browser app for analysing cDNA display sequencing data on a Slurm cluster.</b><br>
  Point it at your sequencing files and your library. It takes you from reads to counts, plots and a report.
</p>

<p align="center">
  <a href="#installing">Install</a> ·
  <a href="#starting-it">Start</a> ·
  <a href="#the-eight-steps">The eight steps</a> ·
  <a href="#results">Results</a> ·
  <a href="#tests">Tests</a>
</p>

> **Status: work in progress.** Built for and tested on Northwestern's Quest cluster. It has not been tried on other clusters.

## What happens to your reads

Four stages, always in this order. You don't run any of them yourself: the tool does, as Slurm jobs.

<p align="center">
  <img src="docs/pipeline.svg" alt="1 PEAR merges the two reads. 2 cutadapt trims the adapters. 3 Reads are reduced to plain sequences. 4 Each library sequence is counted." width="100%">
</p>

Stage 3 is what `seqkit fq2fa` does in the by-hand pipeline. Here it happens inside the counting step, so seqkit itself is not run.

The standard commands:

```
pear -j N -f SAMPLE_R1.fastq.gz -r SAMPLE_R2.fastq.gz -o SAMPLE
cutadapt -g FIVE_PRIME...THREE_PRIME -e 0.20 -o SAMPLE.cutadapt.fastq SAMPLE.assembled.fastq
```

The tool adds `-O` (adapter length minus 2) and `--revcomp` to cutadapt by default. Experts can change the
PEAR and cutadapt options under **Settings → Advanced settings**, and the exact commands are shown on the
**Review** page before anything runs.

## Starting it

On a Quest login node:

```
ngs-studio              # start, or reconnect to, your session (charges p30802)
ngs-studio p12345       # charge a different allocation
ngs-studio stop         # end the session; analysis jobs you started keep running
```

`ngs-studio` submits a small Slurm job that serves the app, then prints an `ssh` command and a
link. Run the `ssh` command on your own computer, open the link in your browser, and leave the
terminal open while you work. Nothing heavy ever runs on the login node.

## The eight steps

1. **Welcome**: start a project or reopen one.
2. **Find your data**: choose the folder with your `.fastq.gz` files. Name samples by typing or by uploading a CSV.
3. **Describe your experiment**: add your library (one or more files) and say which samples use it. Each sample uses exactly one library.
4. **Check read quality**: a quick test on 20,000 reads per sample. It reports how many pairs join, how many have the adapters, and how many match the library, and suggests adapters if yours look wrong.
5. **Choose settings**: the standard recipe works for most runs.
6. **Review and run**: see what will happen, the exact commands, and the job scripts.
7. **Watch progress**: each step, with plain-language explanations if something fails. Failed runs can be resumed without repeating finished work.
8. **Explore results**: plots, searchable tables, downloads, a methods paragraph, and "Run again, same settings".

## Results

Every run keeps its own folder with frozen settings and a `run.json` (settings, input file
checksums, program versions, job numbers), so it can be repeated exactly.

- **Read funnel**: read pairs → joined by PEAR → adapters found by cutadapt → matched the library.
- **Percent matching**: how much of the sequencing is our library? Reads that match a library sequence ÷ reads after PEAR and cutadapt.
- **Library coverage**: how much of our library did we see? Library sequences seen at least once ÷ sequences in the library.
- **Sequencing depth**: each sample's share of all reads in the run.
- **Read lengths**: for matched and unmatched reads.
- **Unmatched reads, translated**: synonymous, amino acid change, premature stop, length not a multiple of three, or other.
- **Combined counts**: your library table with one count column per sample; every library sequence kept, in its original order.

### Two different questions

<p align="center">
  <img src="docs/two_questions.svg" alt="Percent matching: how much of the sequencing is our library? Library coverage: how much of our library did we see?" width="100%">
</p>

## Where things are saved

Projects are saved in `cdna_studio_projects`, next to the folder you downloaded this tool into
(you can change this on the first page). Your raw sequencing files are only read, never moved
or changed. If you move them later, the app lets you relink them.

## Installing

On a Quest login node, inside your project folder:

```
git clone git@github.com:tanupriyakumar/ngs-studio.git
cd ngs-studio
install/install.sh <your-allocation>
```

`install/install.sh` does two things. It sets up the `ngs-studio` command (a link in `~/.local/bin`), and it
submits a Slurm job that builds the tool's own Python environment in `env/`, including cutadapt 4.2. The
build takes about ten minutes; the log it names ends with `INSTALL OK` and lists where PEAR and cutadapt
were found. Classroom allocations (`e…`) are refused.

To update later: `ngs-studio stop`, `git pull`, and run `install/install.sh` again only if
`install/environment.yml` changed.

### PEAR

PEAR is free for academic use but may not be redistributed, so it is not installed for you.

- **Members of allocation p30802:** nothing to do. The lab copy of PEAR 0.9.11 listed in `pipeline.yaml` is used.
- **Everyone else:** download PEAR 0.9.11 from https://www.h-its.org/software/pear-paired-end-read-merger/ and
  add its location under `tools:` → `pear:` in `pipeline.yaml`, or set `NGS_STUDIO_PEAR=/path/to/pear`.

If a program can't be found, the app says so on the Review page instead of failing later.

### Still specific to the lab

- The "Standard adapter set" preset offers library files under `/projects/p30802/Tanu`, readable by members of p30802 only. The adapters themselves work for anyone.
- `ngs-studio` charges allocation p30802 unless you type another: `ngs-studio p12345`.
- The end-to-end tests need three real samples and a library: set `NGS_STUDIO_TEST_FASTQ` (a folder of `.fastq.gz` files) and `NGS_STUDIO_TEST_LIB` before running them.

## What's inside

| Folder | Contents |
|---|---|
| `ngsflow/` | The engine: trimming, counting, reports, Slurm runner |
| `studio/` | The browser app (FastAPI server and a plain JavaScript page) |
| `pipeline.yaml` | The steps, their resources and the program locations |
| `bin/` | `ngs-studio` launcher and test launchers |
| `install/` | Environment definition and installer |
| `tests/` | Unit tests and end-to-end tests on real data |
| `docs/` | Logo and README graphics |

## Tests

Tests run as Slurm jobs, never on a login node:

```
bin/run-tests <allocation>     # unit tests
bin/run-e2e4 <allocation>      # full run on real data, reports, and an exact rerun
```
