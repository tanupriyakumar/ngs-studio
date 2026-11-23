"""Notebook helpers for ngsflow.

Everything heavy runs as Slurm jobs. These helpers only write small config files, submit jobs
(through the `ngsflow` command), and read small result tables. Works on Python 3.7+.
Pipeline commands run with PIPELINE_PYTHON (needs PyYAML), so the notebook kernel itself doesn't.
"""
import csv
import glob
import json
import os
import re
import subprocess

from . import samples as _samples

PKG = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PIPELINE_PYTHON = "/hpc/software/mamba/23.1.0/bin/python3"
BCL_CONVERT = "/software/bcl-convert/4.3.6/usr/bin/bcl-convert"


def _manifest_tools():
    """PEAR and cutadapt as pipeline.yaml and this machine provide them (see ngsflow/tools.py). Read without PyYAML,
    because the notebook kernel may not have it."""
    from . import tools as toolmod
    listed, cur = {}, None
    path = os.path.join(toolmod.REPO, "pipeline.yaml")
    if os.path.exists(path):
        inside = False
        for line in open(path):
            if re.match(r"^tools:", line):
                inside = True
            elif inside and re.match(r"^\S", line):
                break
            elif inside:
                m = re.match(r"^  (\w+):\s*([^#\[\s][^#]*)?", line)
                if m:
                    cur = m.group(1)
                    listed[cur] = [m.group(2).strip()] if m.group(2) and m.group(2).strip() else []
                else:
                    m = re.match(r"^\s+-\s*([^#\s]+)", line)
                    if m and cur:
                        listed[cur].append(m.group(1))
    return toolmod.resolve(listed)


def _workdir(project_yaml):
    return os.path.join(os.path.dirname(os.path.abspath(project_yaml)), "ngsflow_out")


def _cli(args):
    env = dict(os.environ, PYTHONPATH=PKG + ":" + os.environ.get("PYTHONPATH", ""))
    p = subprocess.run([PIPELINE_PYTHON, "-m", "ngsflow.cli"] + args, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, universal_newlines=True, env=env)
    print(p.stdout)
    return p.returncode == 0


# ------------------------------------------------------------------ 1. files and adapters
COLS = ["sample_id", "name", "group", "role", "adapters", "r1", "r2"]


def find_samples(fastq_dir, lane=None, sample_pattern=None):
    """FASTQ pairs in fastq_dir -> list of dicts (id, r1, r2)."""
    return _samples.discover({"fastq_dir": os.path.abspath(os.path.expanduser(fastq_dir)), "lane": lane,
                              "exclude_samples": ["Undetermined"], "sample_pattern": sample_pattern})


def _guess(sid):
    """'3812-016-BInput_S16_L001' -> name 'BInput', group 'B', role 'input'."""
    core = re.sub(r"_S\d+(_L\d{3})?$", "", sid)
    core = re.sub(r"^\d+-\d+-", "", core)          # drop GMCF '3812-016-' style prefixes
    m = re.match(r"([A-Za-z]+?)(\d+|Input|input)?$", core)
    group = m.group(1) if m else core
    return core, group, ""          # no input/selected roles: the reference is chosen when comparing


def _read_rows(project_dir):
    p = os.path.join(project_dir, "samples.csv")
    if not os.path.exists(p):
        return []
    with open(p, newline="") as fh:
        return [dict((c, (r.get(c) or "")) for c in COLS) for r in csv.DictReader(fh)]


def _write_rows(project_dir, rows):
    os.makedirs(project_dir, exist_ok=True)
    with open(os.path.join(project_dir, "samples.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS)
        w.writeheader()
        w.writerows(rows)


def _table(project_dir):
    import pandas as pd
    p = os.path.join(project_dir, "samples.csv")
    return pd.read_csv(p, keep_default_na=False) if os.path.exists(p) else pd.DataFrame(columns=COLS)


def add_files(project_dir, source, adapters="", lane=None, sample_pattern=None):
    """Add FASTQ pairs to the project's samples.csv.

    source: a folder, a glob of R1 files ("/path/*A5*_R1_001.fastq.gz"), or a list of R1 paths.
    adapters: name of an adapter set to assign to these files (can also be done later).
    Files already listed are skipped, so it is safe to re-run. Edit samples.csv by hand any time."""
    project_dir = os.path.abspath(project_dir)
    if isinstance(source, (list, tuple)):
        r1s = [os.path.abspath(os.path.expanduser(x)) for x in source]
    elif os.path.isdir(os.path.expanduser(source)):
        r1s = [x["r1"] for x in find_samples(source, lane, sample_pattern)]
    else:
        r1s = sorted(glob.glob(os.path.expanduser(source)))
    rows = _read_rows(project_dir)
    known_ids = {r["sample_id"]: r for r in rows}
    known_files = {r["r1"] for r in rows if r["r1"]}
    added, skipped = 0, []
    for r1 in r1s:
        m = _samples.R1_RE.match(os.path.basename(r1))
        r2 = r1.replace("_R1_001", "_R2_001")
        if not m or not os.path.exists(r2):
            skipped.append(os.path.basename(r1) + " (no matching R2 or not an R1 file)")
            continue
        if r1 in known_files:
            continue
        if sample_pattern and not re.search(sample_pattern, m.group("sample")):
            continue
        sid = m.group("sample") + ("_" + m.group("lane") if m.group("lane") else "")
        if sid in known_ids and known_ids[sid]["r1"] and known_ids[sid]["r1"] != r1:
            skipped.append("%s (a different file with the same sample name is already listed)" % os.path.basename(r1))
            continue
        name, group, role = _guess(sid)
        if sid in known_ids:          # row existed without file paths (older samples.csv): fill them in
            known_ids[sid].update(r1=r1, r2=r2, adapters=known_ids[sid]["adapters"] or adapters)
        else:
            row = dict(sample_id=sid, name=name, group=group, role=role, adapters=adapters, r1=r1, r2=r2)
            rows.append(row)
            known_ids[sid] = row
        known_files.add(r1)
        added += 1
    _write_rows(project_dir, rows)
    print("added %d file pair(s); %d sample(s) in total" % (added, len(rows)))
    for x in skipped:
        print("  skipped:", x)
    return _table(project_dir)


def library(path, seq_column=None, id_column=None, name=None, remove_before=None, remove_after=None,
            trim_start=None, trim_end=None):
    """Describe a reference library file and preview it. Returns a spec for add_adapters(libraries=[...]).

    path:       CSV or TSV (optionally .gz)
    seq_column: column NAME holding the DNA sequence (or a 0-based number if the file has no header row).
                Leave out to pick the column that looks like DNA.
    id_column:  optional column with the design/variant name; carried into the count files.
    Library region (what is compared with the reads), independent of the cutadapt adapters:
      remove_before / remove_after: remove everything up to and including / from these sequences
      trim_start / trim_end:        remove a fixed number of bases
      none of these:                remove the cutadapt adapters (default)"""
    from . import library as libmod
    path = os.path.abspath(os.path.expanduser(path))
    spec = {"path": path, "seq_col": seq_column, "id_col": id_column,
            "name": name or re.sub(r"\.(csv|tsv|txt)(\.gz)?$", "", os.path.basename(path))}
    if remove_before or remove_after:
        for v in (remove_before, remove_after):
            if v and not re.match(r"^[ACGTNacgtn]+$", v.strip()):
                raise libmod.LibraryError("library region sequences may only contain A, C, G, T, N")
        spec["strip_5p"], spec["strip_3p"] = (remove_before or "").strip().upper(), (remove_after or "").strip().upper()
    elif trim_start or trim_end:
        spec["trim_start"], spec["trim_end"] = int(trim_start or 0), int(trim_end or 0)
    r = libmod.resolve(spec)       # raises a readable error if a column is wrong
    cols = r["columns"]
    print("%s\n  %s | sequence column: %r%s\n  e.g. %s" % (
        path, "header row" if r["header"] else "no header row (columns are numbers)", cols[r["seq_idx"]],
        (" | id column: %r" % cols[r["id_idx"]]) if r["id_idx"] is not None else "", r["example"]))
    spec["seq_col"] = cols[r["seq_idx"]] if r["header"] else r["seq_idx"]
    if r["id_idx"] is not None:
        spec["id_col"] = cols[r["id_idx"]] if r["header"] else r["id_idx"]
    return spec


def _load_sets(project_dir):
    p = os.path.join(project_dir, "adapters.json")
    return json.load(open(p)) if os.path.exists(p) else {}


PRESET_DIR = os.path.join(PKG, "presets", "adapter_sets")
_SAME = ("five_prime_flank", "three_prime_flank", "mode", "either_orientation", "error_rate", "read_trim_start", "read_trim_end")


def adapter_presets():
    """Saved adapter-set presets (e.g. 'Standard adapter set', 'SpyCatcher03_DMS'): {label: settings}.
    Add one by dropping a JSON file into presets/adapter_sets/."""
    out = {}
    for f in sorted(glob.glob(os.path.join(PRESET_DIR, "*.json"))):
        d = json.load(open(f))
        out[d.get("label") or os.path.basename(f)[:-5]] = d
    std = out.pop("Standard adapter set", None)          # the standard one is listed first
    return dict(([("Standard adapter set", std)] if std else []) + list(out.items()))


def standard_adapter_set():
    return adapter_presets().get("Standard adapter set")


def preset_label(a):
    """Label of the preset an adapter set matches exactly, else None.
    A preset without libraries matches on adapters/settings alone (each project adds its own library)."""
    key = lambda l: tuple(sorted((k, str(v)) for k, v in l.items() if k != "name"))
    for label, p in adapter_presets().items():
        if not all((a.get(k) or 0) == (p.get(k) or 0) for k in _SAME):
            continue
        if p.get("libraries") and sorted(map(key, a.get("libraries") or [])) != sorted(map(key, p["libraries"])):
            continue
        return label
    return None


def is_standard(a):
    return preset_label(a) == "Standard adapter set"


def _new_set_id(sets):
    i = 1
    while "set%d" % i in sets:
        i += 1
    return "set%d" % i


def add_adapters(project_dir, five_prime_flank="", three_prime_flank="", mode="pear",
                 either_orientation=False, libraries=(), keep_5p=None, keep_3p=None, error_rate=0.1,
                 cutadapt_extra_args=(), samples=None, read_trim_start=0, read_trim_end=0, set_id=None):
    """Add (or, with set_id, update) an adapter set: cutadapt adapters + read-pair handling + reference library.
    Adapter sets have no names; they are shown by their adapters and library. Returns the set's internal id.

    mode: "pear" (R1/R2 overlap -> merge), "paired" (they don't -> insert start|end), "r1_only".
    samples: which samples use it: "all", "unassigned", a list of names/sample ids, or a regex on the name.
    """
    project_dir = os.path.abspath(project_dir)
    for k, v in (("five_prime_flank", five_prime_flank), ("three_prime_flank", three_prime_flank)):
        if v and not re.match(r"^[ACGTNacgtn]+$", v.strip()):
            raise ValueError("%s must contain only A, C, G, T, N" % k)
    if mode not in ("pear", "paired", "r1_only"):
        raise ValueError("mode must be 'pear', 'paired' or 'r1_only'")
    sets = _load_sets(project_dir)
    sid = set_id or _new_set_id(sets)
    sets[sid] = {"five_prime_flank": five_prime_flank.strip().upper(), "three_prime_flank": three_prime_flank.strip().upper(),
                 "mode": mode, "either_orientation": bool(either_orientation), "error_rate": error_rate,
                 "keep_5p": keep_5p, "keep_3p": keep_3p, "cutadapt_extra_args": list(cutadapt_extra_args),
                 "read_trim_start": int(read_trim_start or 0), "read_trim_end": int(read_trim_end or 0),
                 "libraries": [dict(l, path=os.path.abspath(os.path.expanduser(l["path"]))) for l in libraries]}
    label = preset_label(sets[sid])
    if label:
        sets[sid]["label"] = label
    os.makedirs(project_dir, exist_ok=True)
    json.dump(sets, open(os.path.join(project_dir, "adapters.json"), "w"), indent=1)
    from . import construct
    print("saved adapter set: %s" % construct.describe_set(sets[sid]))
    if samples is not None:
        assign_adapters(project_dir, sid, samples)
    else:
        setup(project_dir)
    return sid


def assign_adapters(project_dir, set_id, samples):
    """Assign adapter set `set_id` to samples: "all", "unassigned", a list of names/ids, or a regex on the name.
    Samples previously on this set but not picked now are taken off it."""
    project_dir = os.path.abspath(project_dir)
    rows = _read_rows(project_dir)
    if isinstance(samples, (list, tuple, set)):
        pick = lambda r: r["name"] in samples or r["sample_id"] in samples
    elif samples == "all":
        pick = lambda r: True
    elif samples == "unassigned":
        pick = lambda r: not r["adapters"] or r["adapters"] == set_id
    else:
        pick = lambda r: re.search(samples, r["name"]) is not None
    n = 0
    for r in rows:
        if pick(r):
            r["adapters"] = set_id
            n += 1
        elif r["adapters"] == set_id:
            r["adapters"] = ""
    _write_rows(project_dir, rows)
    print("assigned to %d sample(s)" % n)
    setup(project_dir)


def remove_adapters(project_dir, set_id):
    """Delete an adapter set; its samples are left without one."""
    project_dir = os.path.abspath(project_dir)
    sets = _load_sets(project_dir)
    sets.pop(set_id, None)
    json.dump(sets, open(os.path.join(project_dir, "adapters.json"), "w"), indent=1)
    rows = _read_rows(project_dir)
    freed = [r["name"] for r in rows if r["adapters"] == set_id]
    for r in rows:
        if r["adapters"] == set_id:
            r["adapters"] = ""
    _write_rows(project_dir, rows)
    return freed


def setup(project_dir):
    """Show adapter sets and which samples use them."""
    project_dir = os.path.abspath(project_dir)
    sets, t = _load_sets(project_dir), _table(project_dir)
    from . import construct
    print("Adapter sets:")
    for k, a in sets.items():
        used = int((t["adapters"] == k).sum()) if len(t) else 0
        print("  %s · %s -> %d sample(s)" % (construct.describe_set(a, short=40), a["mode"], used))
    if not sets:
        print("  (none yet - add one with nb.add_adapters)")
    if len(t):
        un = t[t["adapters"] == ""]
        bad = t[(t["adapters"] != "") & (~t["adapters"].isin(list(sets)))]
        if len(un):
            print("Samples without an adapter set (they will only be read-checked): %s" % ", ".join(un["name"]))
        if len(bad):
            print("Samples pointing at a deleted adapter set: %s" % ", ".join(bad["name"]))
    return t[["sample_id", "name", "group", "role", "adapters"]] if len(t) else t


def sample_table(project_dir, fastq_dir=None, lane=None, sample_pattern=None):
    """Back-compatible: add a folder (if given) and show the table."""
    if fastq_dir:
        add_files(project_dir, fastq_dir, lane=lane, sample_pattern=sample_pattern)
    return setup(project_dir)


# ------------------------------------------------------------------ 2. project
def write_project(project_dir, name, account, fastq_dir=None, run_dir=None, sample_sheet=None, lane=None,
                  sample_pattern=None, five_prime_flank="", three_prime_flank="", either_orientation=False,
                  merge_mode="pear", keep_5p=None, keep_3p=None, libraries=(), min_count=None,
                  error_rate=0.1, check_reads=20000, resources=None, tools=None):
    """Write <project_dir>/project.yaml from plain settings. Returns its path.

    libraries: list of {"name", "path", "seq_col", "header"} (empty = count every sequence).
    merge_mode: "pear" (reads overlap), "paired" (they don't: count insert start|end), "r1_only".
    """
    if not account:
        raise ValueError("Set ACCOUNT (the Slurm allocation to charge). There is no default on purpose.")
    if account == "a9009" or account.startswith("e"):
        raise ValueError("Account %s is not allowed (a9009 / classroom allocations)." % account)
    project_dir = os.path.abspath(project_dir)
    os.makedirs(project_dir, exist_ok=True)
    names = {}
    sp = os.path.join(project_dir, "samples.csv")
    if os.path.exists(sp):
        with open(sp) as fh:
            for row in csv.DictReader(fh):
                if row.get("name"):
                    names[row["sample_id"]] = row["name"]
    res = resources or {}
    cfg = {
        "project": re.sub(r"\W+", "_", name),
        "slurm": dict({"account": account, "partition": "normal",
                       "bcl_convert": {"cpus": 8, "mem": "64G", "time": "6:00:00"},
                       "check": {"cpus": 4, "mem": "16G", "time": "1:00:00"},
                       "merge": {"cpus": 8, "mem": "16G", "time": "4:00:00"},
                       "count": {"cpus": 1, "mem": "32G", "time": "3:00:00"},
                       "summary": {"cpus": 1, "mem": "8G", "time": "0:30:00"}}, **res),
        "tools": dict({"python": PIPELINE_PYTHON, "pear": _manifest_tools()["pear"], "cutadapt": _manifest_tools()["cutadapt"],
                       "bcl_convert": BCL_CONVERT, "env_setup": []}, **(tools or {})),
        "fastq_dir": os.path.abspath(fastq_dir) if fastq_dir else os.path.join(project_dir, "fastq"),
        "lane": lane, "exclude_samples": ["Undetermined"], "sample_pattern": sample_pattern,
        "construct": {"five_prime_flank": five_prime_flank.strip().upper(), "three_prime_flank": three_prime_flank.strip().upper(),
                      "either_orientation": bool(either_orientation), "error_rate": error_rate, "discard_untrimmed": True},
        "merge": {"mode": merge_mode, "keep_intermediate": False,
                  "paired": {"keep_5p": keep_5p, "keep_3p": keep_3p}},
        # min_count left unset = per sample: 1 when it has a reference library, 2 when counting everything
        "count": dict({"libraries": [dict(l, path=os.path.abspath(os.path.expanduser(l["path"]))) for l in libraries]},
                      **({"min_count": min_count} if min_count is not None else {})),
        "check": {"reads": check_reads},
        "qc": {"min_reads": 50000, "min_library_pct": 50, "min_assembled_pct": 50},
        "rename": names,
    }
    sets = _load_sets(project_dir)
    if sets:
        cfg["adapter_sets"] = sets
    if os.path.exists(sp) and any(r["r1"] for r in _read_rows(project_dir)):
        cfg["samples_csv"] = sp
    if run_dir:
        cfg["bcl_convert"] = {"run_dir": os.path.abspath(run_dir), "sample_sheet": os.path.abspath(sample_sheet),
                              "extra_args": ["--create-fastq-for-index-reads", "true", "--bcl-num-parallel-tiles", "1"]}
    path = os.path.join(project_dir, "project.yaml")
    try:
        import yaml
        text = yaml.safe_dump(cfg, sort_keys=False)
    except ImportError:            # JSON is valid YAML
        text = json.dumps(cfg, indent=2)
    with open(path, "w") as fh:
        fh.write(text)
    print("wrote", path)
    return path


# ------------------------------------------------------------------ 3. run
def preview(project_yaml, stages=None):
    """Pre-flight checks + show what would be submitted. Submits nothing."""
    return _cli(["run", project_yaml, "--dry-run"] + (["--stages", stages] if stages else []))


def run_check(project_yaml):
    """Submit only the read check (a few minutes). Then look at it with show_check()."""
    return _cli(["run", project_yaml, "--stages", "check"])


def run_all(project_yaml, skip_check=False):
    """Submit check -> merge -> count -> summary (and bcl-convert first if configured)."""
    stages = (["bcl_convert"] if "bcl_convert:" in open(project_yaml).read() or '"bcl_convert": {"run_dir"' in open(project_yaml).read() else []) \
        + ([] if skip_check else ["check"]) + ["merge", "count", "summary"]
    return _cli(["run", project_yaml, "--stages", ",".join(stages)])


def show_check(project_yaml):
    p = os.path.join(_workdir(project_yaml), "check", "check.txt")
    print(open(p).read() if os.path.exists(p) else "No check result yet - is the check job still running? Try status().")


def status(project_yaml):
    """Job states for the most recent submission + per-sample progress."""
    w = _workdir(project_yaml)
    jf = os.path.join(w, "jobs.json")
    if not os.path.exists(jf):
        print("Nothing submitted yet.")
        return
    last = json.load(open(jf))[-1]
    ids = [j["id"] for j in last["jobs"]]
    q = subprocess.run(["squeue", "-h", "-j", ",".join(ids), "-o", "%i|%T"], stdout=subprocess.PIPE,
                       stderr=subprocess.DEVNULL, universal_newlines=True).stdout
    live = {}
    for line in q.splitlines():
        jid, st = line.split("|")
        live.setdefault(jid.split("_")[0], set()).add(st.lower())
    print("submitted", last["time"])
    for j in last["jobs"]:
        print("  %-12s job %-10s %s" % (j["stage"], j["id"], "/".join(sorted(live[j["id"]])) if j["id"] in live else "finished"))
    try:
        rows = _samples.read_manifest(w)
        qc = os.path.join(w, "qc")
        m = sum(os.path.exists(os.path.join(qc, r["id"] + ".merge.json")) for r in rows)
        c = sum(os.path.exists(os.path.join(qc, r["id"] + ".count.json")) for r in rows)
        print("  samples: %d   merged: %d   counted: %d" % (len(rows), m, c))
        for r in rows:                                   # samples being counted right now
            pf = os.path.join(qc, r["id"] + ".count.progress")
            if os.path.exists(pf) and not os.path.exists(os.path.join(qc, r["id"] + ".count.json")):
                done, total = open(pf).read().split()[:2]
                done, total = int(done), int(total)
                print("    counting %-28s %s%s reads" % (r["id"], format(done, ","),
                      " of %s (%d%%)" % (format(total, ","), 100 * done // total) if total else ""))
    except Exception:
        pass
    if not live and not os.path.exists(os.path.join(w, "qc_summary.tsv")):
        logs = sorted(glob.glob(os.path.join(w, "logs", "*.err")), key=os.path.getmtime)[-3:]
        if logs:
            print("\nAll jobs left the queue but there are no results. Last error logs:")
            for l in logs:
                print("---", l)
                print("".join(open(l).readlines()[-8:]))


# ------------------------------------------------------------------ 4. results
def qc_table(project_yaml):
    import pandas as pd
    return pd.read_csv(os.path.join(_workdir(project_yaml), "qc_summary.tsv"), sep="\t")


def show_report(project_yaml):
    from IPython.display import HTML, display
    p = os.path.join(_workdir(project_yaml), "report.html")
    display(HTML(open(p).read()) if os.path.exists(p) else "No report yet.")


def counts(project_yaml):
    """Count matrix: one row per variant, one column per sample (friendly names)."""
    import pandas as pd
    return pd.read_csv(os.path.join(_workdir(project_yaml), "count_matrix.csv"), index_col=0)


def enrichment(count_matrix, input_col, selected_cols=None, pseudocount=1.0, min_input=1):
    """log2 enrichment of each selected sample over the input, on reads-per-million.
    Variants with fewer than `min_input` input reads are dropped (their ratios are noise)."""
    import numpy as np
    cpm = count_matrix / count_matrix.sum(axis=0) * 1e6
    sel = selected_cols or [c for c in count_matrix.columns if c != input_col]
    keep = count_matrix[input_col] >= min_input
    out = np.log2((cpm.loc[keep, sel] + pseudocount) / (cpm.loc[keep, [input_col]].values + pseudocount))
    return out


def compare_with_old_counts(project_yaml, old_counts_dir, sample_id, old_col="count_1"):
    """Join new counts for one sample with an older pipeline's counts CSV (dna-seq, count_1)."""
    import pandas as pd
    w = _workdir(project_yaml)
    new = pd.read_csv(os.path.join(w, "counts", sample_id + ".csv"), index_col=0)["count"]
    base = re.sub(r"_L\d{3}$", "", sample_id)
    cand = glob.glob(os.path.join(old_counts_dir, base + "*.csv"))
    if not cand:
        raise FileNotFoundError("no old counts for %s in %s" % (base, old_counts_dir))
    old = pd.read_csv(cand[0], index_col=0)[old_col]
    df = pd.concat([old.rename("old"), new.rename("new")], axis=1).fillna(0)
    both = df[(df.old > 0) & (df.new > 0)]
    print("%s: old %d variants (%d reads) | new %d variants (%d reads) | shared %d | Spearman r on shared = %.3f"
          % (sample_id, (df.old > 0).sum(), df.old.sum(), (df.new > 0).sum(), df.new.sum(), len(both),
             both.old.corr(both.new, method="spearman") if len(both) > 2 else float("nan")))
    return df


# ------------------------------------------------------------------ enrichment as a Slurm job
def run_enrichment(project_yaml, input_sample, selected, min_input=5):
    """Submit an enrichment job (the count matrix is too big to load on the Jupyter node)."""
    return _cli(["enrich", project_yaml, "--input", input_sample, "--selected", ",".join(selected), "--min-input", str(int(min_input))])


def enrichment_result(project_yaml):
    """(state, info) for the latest enrichment job: state is 'none', 'running', 'done' or 'failed'."""
    d = os.path.join(_workdir(project_yaml), "enrichment")
    lf = os.path.join(d, "latest.json")
    if not os.path.exists(lf):
        return "none", {}
    info = json.load(open(lf))
    info.update(csv=os.path.join(d, info["tag"] + ".csv"), top=os.path.join(d, info["tag"] + "_top100.csv"),
                png=os.path.join(d, info["tag"] + ".png"))
    q = subprocess.run(["squeue", "-h", "-j", info["job"]], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True).stdout
    if q.strip():
        return "running", info
    if os.path.exists(info["png"]):
        return "done", info
    errs = sorted(glob.glob(os.path.join(_workdir(project_yaml), "logs", "enrich_*%s*.err" % info["job"])))
    info["error"] = "".join(open(errs[-1]).readlines()[-6:]) if errs else ""
    return "failed", info


def library_ends(path, seq_column=None):
    """Suggest the constant start/end sequences of a library's designs (to use as remove_before / remove_after)."""
    from . import library as libmod
    r = libmod.detect_ends({"path": os.path.abspath(os.path.expanduser(path)), "seq_col": seq_column})
    print("first %d designs: start %s | end %s" % (r["rows"], (r["start"] or {}).get("sequence", "-"), (r["end"] or {}).get("sequence", "-")))
    return r
