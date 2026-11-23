# cDNA Display NGS Studio

A browser app for analysing cDNA display sequencing data on Northwestern's Quest cluster.
You point it at your sequencing files and your library, and it takes you from reads to
counts, plots and a report. No commands to type after it starts.

> **Status: private, work in progress.** It runs on the author's Quest account today.
> Some paths are still specific to that account; see [Before a lab-mate can use it](#before-a-lab-mate-can-use-it).

## What it does

Four stages, always in this order. The tool runs them for you as Slurm jobs.

| Stage | Program | What happens | You get |
|---|---|---|---|
| 1 | PEAR | Joins Read 1 and Read 2 of each molecule where they overlap | One read per molecule |
| 2 | cutadapt | Finds the constant adapters on both sides and cuts them off | Only the variable part of each read |
| 3 | (seqkit) | Reads are reduced to plain sequences. This happens inside the counting step, so seqkit itself is not run | A plain list of sequences |
| 4 | Matching counts | Each read is compared with your library; an exact match adds one to that library sequence | A table of counts per library sequence, per sample |

The standard commands are the lab's usual ones:

```
pear -j N -f SAMPLE_R1.fastq.gz -r SAMPLE_R2.fastq.gz -o SAMPLE
cutadapt -g FIVE_PRIME...THREE_PRIME -e 0.20 -o SAMPLE.cutadapt.fastq SAMPLE.assembled.fastq
```

The tool adds `-O` (adapter length minus 2) and `--revcomp` to cutadapt by default. Experts can
change the PEAR and cutadapt options under **Settings → Advanced settings**, and the exact
commands are shown on the **Review** page before anything runs.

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

Percent matching and library coverage answer different questions. Sequencing deeper raises
coverage; it hardly changes percent matching.

## Where things are saved

Projects are saved in `cdna_studio_projects`, next to the folder you downloaded this tool into
(you can change this on the first page). Your raw sequencing files are only read, never moved
or changed. If you move them later, the app lets you relink them.

## Installing

```
git clone git@github.com:tanupriyakumar/ngs-studio.git
cd ngs-studio
install/install.sh <your-allocation>      # builds the Python environment as a Slurm job
ln -s "$PWD/bin/ngs-studio" ~/.local/bin/ngs-studio
```

Classroom allocations (`e…`) are refused. PEAR 0.9.11 and cutadapt 4.2 must be available; their
locations are set under `tools:` in `pipeline.yaml`.

### Before a lab-mate can use it

These are still specific to the author's account and need changing first:

- `pipeline.yaml` → `tools:` points at one user's copies of PEAR and cutadapt.
- The "Standard adapter set" preset points at library files under `/projects/p30802/Tanu`.
- The notebooks contain a hard-coded path to the tool.
- The installer does not yet create the `ngs-studio` command (the `ln -s` line above does it by hand).

## What's inside

| Folder | Contents |
|---|---|
| `ngsflow/` | The engine: trimming, counting, reports, Slurm runner |
| `studio/` | The browser app (FastAPI server and a plain JavaScript page) |
| `pipeline.yaml` | The steps, their resources and the program locations |
| `bin/` | `ngs-studio` launcher and test launchers |
| `install/` | Environment definition and installer |
| `tests/` | Unit tests and end-to-end tests on real data |
| `docs/` | Pipeline inventory and design decisions |

## Tests

Tests run as Slurm jobs, never on a login node:

```
bin/run-tests <allocation>     # unit tests
bin/run-e2e4 <allocation>      # full run on real data, reports, and an exact rerun
```
