"""`ngsflow new <dir>`: ask plain questions, write project.yaml."""
import csv
import glob
import os
import re
import sys
import xml.etree.ElementTree as ET

import yaml

from . import checks, presets, resources


def ask(q, default=None):
    d = " [%s]" % default if default else ""
    while True:
        a = input("%s%s: " % (q, d)).strip()
        if a:
            return a
        if default is not None:
            return default


def choose(q, options, labels=None):
    print("\n" + q)
    for i, o in enumerate(options, 1):
        print("  %d) %s" % (i, labels[i - 1] if labels else o))
    while True:
        a = input("Enter a number: ").strip()
        if a.isdigit() and 1 <= int(a) <= len(options):
            return options[int(a) - 1]


def run_info(run_dir):
    p = os.path.join(run_dir, "RunInfo.xml")
    if not os.path.exists(p):
        return None
    r = ET.parse(p).getroot()
    return {"id": r.find("Run").get("Id"), "flowcell": r.findtext("Run/Flowcell"),
            "date": (r.findtext("Run/Date") or "")[:10], "lanes": r.find("Run/FlowcellLayout").get("LaneCount")}


def sheet_samples(path):
    ids, on = [], False
    for row in csv.reader(open(path, newline="", errors="replace")):
        if row and row[0].startswith("["):
            on = row[0].startswith("[BCLConvert_Data]") or row[0].startswith("[Data]")
            hdr = None
            continue
        if on and row and row[0] and row[0] != "Sample_ID":
            ids.append(row[0].strip())
    return ids


def main(a):
    outdir = os.path.abspath(a.dir)
    os.makedirs(outdir, exist_ok=True)
    print("== ngsflow: new project in %s ==" % outdir)
    pres = presets.list_presets()
    if not pres:
        sys.exit("No presets found in %s" % presets.DIR)
    key = choose("What kind of experiment is this?", list(pres), ["%s - %s" % (v["title"], " ".join(v["description"].split())) for v in pres.values()])
    p = pres[key]
    cfg = {"project": re.sub(r"\W+", "_", ask("Short name for this project", os.path.basename(outdir)))}

    accts = checks.user_accounts()
    if accts:
        acct = choose("Which allocation should the jobs be charged to?", accts)
    else:
        acct = ask("Which Slurm account should be charged? (couldn't look yours up)")
    cfg["slurm"] = {"account": acct}
    cfg["tools"] = dict(p.get("tools") or {}, bcl_convert="/software/bcl-convert/4.3.6/usr/bin/bcl-convert", env_setup=[])

    ids = []
    if input("\nDo you still need to convert the sequencer's raw files (BCL) to FASTQ? [Y/n]: ").strip().lower() != "n":
        run_dir = os.path.abspath(os.path.expanduser(ask("Path to the sequencer run folder")))
        ri = run_info(run_dir)
        print("  -> %s" % ("run %s, flowcell %s, %s, %s lane(s)" % (ri["id"], ri["flowcell"], ri["date"], ri["lanes"]) if ri else
                           "warning: no RunInfo.xml here, is this the right folder?"))
        guess = sorted(glob.glob(os.path.join(run_dir, "*SampleSheet*.csv")))
        sheet = os.path.abspath(os.path.expanduser(ask("Path to the SampleSheet.csv", guess[0] if guess else None)))
        if os.path.exists(sheet):
            ids = sheet_samples(sheet)
            print("  -> %d samples in the SampleSheet" % len(ids))
        cfg["bcl_convert"] = {"run_dir": run_dir, "sample_sheet": sheet,
                              "extra_args": ["--create-fastq-for-index-reads", "true", "--bcl-num-parallel-tiles", "1"]}
        cfg["fastq_dir"] = os.path.join(outdir, "fastq")
    else:
        cfg["fastq_dir"] = os.path.abspath(os.path.expanduser(ask("Folder containing the FASTQ files")))
    lane = input("Only use one lane (e.g. L008)? Press Enter for all: ").strip()
    cfg["lane"] = lane or None
    cfg["exclude_samples"] = ["Undetermined"]
    cfg["merge"], cfg["count"], cfg["qc"] = p["merge"], p["count"], p.get("qc", {})

    # --- resources: a few plain questions instead of --mem/--time ---
    n = len(ids) or int(ask("\nHow many samples are in this run?", "10"))
    depth = choose("Roughly how deep was each sample sequenced?",
                   ["small", "medium", "large", "huge"],
                   ["Small   - a few million reads (a small shared lane)",
                    "Medium  - ~20 million reads",
                    "Large   - ~80 million reads (most of a lane for a few samples)",
                    "Huge    - 200 million+ reads (one or two samples on a lane)"])
    urgent = input("\nDo you need results as fast as possible? (uses the quick queue when the job is small enough) [y/N]: ").strip().lower() == "y"
    libbytes = sum(os.path.getsize(l["path"]) for l in cfg["count"]["libraries"] if os.path.exists(l["path"]))
    res = resources.estimate(depth, libbytes, urgent)
    short = res.pop("_use_short")
    print("\nI'll request:\n" + resources.describe(res, n, depth))
    if short:
        print("  (quick queue: your samples are small enough to run there)")
    if input("Use these? [Y/n]: ").strip().lower() == "n":
        res["merge"]["time"] = ask("  merge time per sample (H:MM:SS)", res["merge"]["time"])
        res["merge"]["mem"] = ask("  merge memory", res["merge"]["mem"])
        res["count"]["time"] = ask("  count time per sample (H:MM:SS)", res["count"]["time"])
        res["count"]["mem"] = ask("  count memory", res["count"]["mem"])
    cfg["slurm"].update(res)
    if short:
        cfg["slurm"]["merge"]["partition"] = cfg["slurm"]["count"]["partition"] = "short"

    if ids and input("\nGive samples friendly names now? [y/N]: ").strip().lower() == "y":
        names = {}
        for i in ids:
            n = input("  name for %s (Enter to keep): " % i).strip()
            if n:
                names[i] = n
        cfg["rename"] = names
    else:
        cfg["rename"] = {}
    path = os.path.join(outdir, "project.yaml")
    yaml.safe_dump(cfg, open(path, "w"), sort_keys=False)
    print("\nWrote %s\nNext: ngsflow run %s --dry-run    (then without --dry-run to submit)" % (path, path))
    print("Note: sample friendly names are matched against FASTQ names (e.g. S1 -> S1_S1_L001);"
          " check qc_summary.tsv after the run and edit `rename:` if needed.")
