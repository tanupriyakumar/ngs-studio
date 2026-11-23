"""The logic behind each wizard screen. No web code here: studio/server.py exposes these functions.

A project folder holds `studio.json` (everything the user entered). `materialize()` turns it into the
engine's files (samples.csv, project.yaml); the runner then builds the jobs. Raw data is only ever read.

Rule from the project owner: every sample is matched against exactly ONE library. Internally each library
becomes its own adapter set (same adapters, that library), and a sample points at its library's set.
"""
import getpass
import json
import math
import os
import re
import time

import yaml

from ngsflow import checks, config, construct, manifest, runner, samples as samplemod, slurm
from ngsflow import library as libmod

HOME = os.path.expanduser("~/.cdna-studio")
DNA = re.compile(r"^[ACGTN]*$")
MODES = {"pear": "Merge Read 1 and Read 2 (they overlap)", "paired": "They don't overlap: use the start and the end", "r1_only": "Use Read 1 only"}


class UserError(Exception):
    """A problem the user can fix; the message is shown to them as is."""


# ------------------------------------------------------------------ places
def base_dir():
    """Where projects (and their run history) are saved. Default: a folder next to the downloaded tool, so it
    lives in the same allocation as the download and is not purged like scratch. Changeable with set_base()."""
    if os.environ.get("CDNA_STUDIO_BASE"):
        return os.environ["CDNA_STUDIO_BASE"]
    try:
        b = open(os.path.join(HOME, "base")).read().strip()
        if b:
            return b
    except OSError:
        pass
    return os.path.join(os.path.dirname(manifest.REPO), "cdna_studio_projects")


def set_base(path):
    real = os.path.realpath(os.path.expanduser(path or ""))
    if not path or not os.path.isabs(os.path.expanduser(path)):
        raise UserError("Give the full path of a folder.")
    try:
        os.makedirs(real, exist_ok=True)
    except OSError:
        raise UserError("That folder can't be created. Check the path and your permissions.")
    if not os.access(real, os.W_OK):
        raise UserError("You can't write in that folder.")
    os.makedirs(HOME, exist_ok=True)
    open(os.path.join(HOME, "base"), "w").write(real)
    return real


def roots():
    """Folders the file browser may show: the user's home, scratch and project spaces (PRD D1)."""
    out = [os.path.expanduser("~"), "/scratch/%s" % getpass.getuser()]
    out += ["/projects/%s" % a for a in slurm.accounts()]
    out.append(base_dir())
    return [os.path.realpath(r) for r in out if os.path.isdir(r) and os.access(r, os.R_OK)]



def _allowed(path):
    """Resolve a path the user typed or picked. Explains, in words, what is wrong with it."""
    p = os.path.expanduser((path or "").strip())
    if not p.startswith("/"):
        raise UserError("A path starts with / and names every folder down to the one you want, for example "
                        "/projects/p30802/yourname/data. Click Browse to pick it instead of typing.")
    real = os.path.realpath(p)
    if not os.path.exists(real):
        cur = "/"
        for part in [x for x in p.split("/") if x]:
            nxt = os.path.join(cur, part)
            if not os.path.exists(nxt):
                raise UserError("I can't find that path. '%s' exists, but there is nothing called '%s' inside it. "
                                "Check the spelling, or click Browse to pick it." % (cur, part))
            cur = nxt
    if not any(real == r or real.startswith(r + os.sep) for r in roots()):
        raise UserError("That is outside your own spaces (your home, your scratch and your project folders). Click Browse to see them.")
    return real



LIB_FILE = re.compile(r"\.(csv|tsv|txt)(\.gz)?$", re.I)


def browse(path=None, files=False):
    """List folders (and, with files=True, table files) so the user can pick instead of typing a path."""
    if not path:
        return {"path": None, "parent": None, "dirs": [{"name": r, "path": r} for r in roots()], "files": [], "pairs": 0}
    real = _allowed(path)
    if os.path.isfile(real):
        real = os.path.dirname(real)
    try:
        names = sorted(os.listdir(real))
    except PermissionError:
        raise UserError("You don't have permission to open that folder.")
    dirs = [{"name": n, "path": os.path.join(real, n)} for n in names
            if not n.startswith(".") and os.path.isdir(os.path.join(real, n))][:500]
    found = [{"name": n, "path": os.path.join(real, n)} for n in names if LIB_FILE.search(n) and os.path.isfile(os.path.join(real, n))][:500] if files else []
    parent = os.path.dirname(real)
    if not any(parent == r or parent.startswith(r + os.sep) for r in roots()):
        parent = None
    return {"path": real, "parent": parent, "dirs": dirs, "files": found, "pairs": 0 if files else len(_pairs(real))}


def _pairs(folder):
    return samplemod.discover({"fastq_dir": folder, "lane": None, "exclude_samples": ["Undetermined"]})


# ------------------------------------------------------------------ projects
def _registry():
    try:
        return json.load(open(os.path.join(HOME, "projects.json")))
    except Exception:
        return []


def _register(d):
    os.makedirs(HOME, exist_ok=True)
    reg = [p for p in _registry() if p != d] + [d]
    json.dump(reg[-100:], open(os.path.join(HOME, "projects.json"), "w"))


def _state_file(d):
    return os.path.join(d, "studio.json")


def load(d):
    d = os.path.realpath(d)
    if d not in _registry() or not os.path.exists(_state_file(d)):
        raise UserError("That project isn't known to this tool.")
    return json.load(open(_state_file(d)))


def save(st):
    tmp = _state_file(st["dir"]) + ".tmp"
    json.dump(st, open(tmp, "w"), indent=1)
    os.replace(tmp, _state_file(st["dir"]))
    return st


def projects():
    out = []
    for d in reversed(_registry()):
        try:
            st = json.load(open(_state_file(d)))
            out.append({"name": st["name"], "dir": d, "samples": len(st["samples"]), "runs": len(st.get("runs", [])),
                        "created": st.get("created")})
        except Exception:
            pass
    return out


def create(name, account=None):
    name = (name or "").strip()
    slug = re.sub(r"\W+", "_", name).strip("_")
    if not slug:
        raise UserError("Give the project a name.")
    os.makedirs(base_dir(), exist_ok=True)
    d = os.path.join(base_dir(), slug)
    if os.path.exists(_state_file(d)):
        _register(os.path.realpath(d))
        return load(d)                       # same name again: reopen it
    if os.path.exists(d) and os.listdir(d):
        raise UserError("A folder called %s already exists there and isn't a project. Choose another name." % slug)
    os.makedirs(d, mode=0o700, exist_ok=True)
    d = os.path.realpath(d)
    st = {"name": name, "dir": d, "created": time.strftime("%Y-%m-%d %H:%M"),
          "account": account or os.environ.get("SLURM_JOB_ACCOUNT") or "",
          "samples": [], "libraries": [], "next_lib": 1,
          "adapters": {"five": "", "three": "", "mode": "pear", "either": True, "preset": None},
          "lib_adapters": {"mode": "have", "start": "", "end": ""},
          "advanced": dict(ADVANCED),
          "check": None, "runs": []}
    _register(d)
    return save(st)


# ------------------------------------------------------------------ data
def _guess_name(sid):
    core = re.sub(r"_S\d+(_L\d{3})?$", "", sid)
    return re.sub(r"^\d+-\d+-", "", core)


def add_files(st, folder):
    folder = _allowed(folder)
    found = _pairs(folder)
    if not found:
        raise UserError("No paired FASTQ files (…_R1_001.fastq.gz with a matching …_R2_001.fastq.gz) in that folder.")
    known_files = {s["r1"] for s in st["samples"]}
    ids = {s["id"] for s in st["samples"]}
    names = {s["name"] for s in st["samples"]}
    added = 0
    for f in found:
        if f["r1"] in known_files:
            continue
        sid = f["id"]
        n = 2
        while sid in ids:
            sid = "%s_%d" % (f["id"], n)
            n += 1
        name = _guess_name(f["id"])
        n = 2
        while name in names:
            name = "%s_%d" % (_guess_name(f["id"]), n)
            n += 1
        size = os.path.getsize(f["r1"]) + os.path.getsize(f["r2"])
        st["samples"].append({"id": sid, "name": name, "r1": f["r1"], "r2": f["r2"], "group": "", "bytes": size, "use": True, "library": None})
        ids.add(sid)
        names.add(name)
        added += 1
    save(st)
    return {"added": added, "skipped": len(found) - added}


def set_samples(st, rows):
    """rows: [{id, name, use, library}]. Validates names and the one-library rule."""
    by_id = {s["id"]: s for s in st["samples"]}
    libs = {l["id"] for l in st["libraries"]}
    seen = set()
    for r in rows:
        s = by_id.get(r.get("id"))
        if not s:
            continue
        name = str(r.get("name", s["name"])).strip()
        if not re.match(r"^[\w.\-]+$", name):
            raise UserError("Sample name '%s': use letters, digits, _ . - only (no spaces)." % name)
        if name in seen:
            raise UserError("Two samples are called '%s'. Every sample needs its own name." % name)
        seen.add(name)
        lib = r.get("library", s["library"])
        if isinstance(lib, (list, tuple)):
            raise UserError("Sample %s: a sample can use only one library." % name)
        if lib is not None and lib not in libs:
            raise UserError("Sample %s points at a library that was removed." % name)
        group = str(r.get("group", s.get("group", ""))).strip()
        if group and not re.match(r"^[\w.\- ]+$", group):
            raise UserError("Group '%s': use letters, digits, spaces, _ . - only." % group)
        s.update(name=name, group=group, use=bool(r.get("use", s["use"])), library=lib)
    return save(st)


CSV_COLS = ["file_sample", "name", "group"]



def samples_csv(st):
    """The sample table as CSV text: also the template to fill in and upload again."""
    import csv
    import io
    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow(CSV_COLS)
    for s in st["samples"]:
        w.writerow([s["id"], s["name"], s.get("group", "")])
    return buf.getvalue()



def import_samples_csv(st, text):
    """Apply names and groups from an uploaded CSV. Rows are matched on the file_sample column, which must not be changed."""
    import csv
    import io
    rows = list(csv.DictReader(io.StringIO(text.lstrip("\ufeff"))))
    if not rows or "file_sample" not in rows[0] or "name" not in rows[0]:
        raise UserError("The CSV needs the columns: %s. Download the table to start from." % ", ".join(CSV_COLS))
    by_id = {s["id"]: s for s in st["samples"]}
    updates, unknown = [], []
    for r in rows:
        sid = (r.get("file_sample") or "").strip()
        if not sid:
            continue
        if sid not in by_id:
            unknown.append(sid)
            continue
        updates.append({"id": sid, "name": (r.get("name") or by_id[sid]["name"]).strip(), "group": (r.get("group") or "").strip()})
    if not updates:
        raise UserError("None of the rows match this project's samples. The file_sample column must be left exactly as downloaded.")
    set_samples(st, updates)
    return {"updated": len(updates), "unknown": unknown}


def relink(st, folder):
    """The raw files were moved: find each sample's files by name in the new folder."""
    folder = _allowed(folder)
    names = set(os.listdir(folder)) if os.path.isdir(folder) else set()
    fixed = 0
    for s in st["samples"]:
        a, b = os.path.basename(s["r1"]), os.path.basename(s["r2"])
        if a in names and b in names:
            new1, new2 = os.path.join(folder, a), os.path.join(folder, b)
            if (new1, new2) != (s["r1"], s["r2"]):
                s["r1"], s["r2"] = new1, new2
                fixed += 1
    save(st)
    missing = [s["name"] for s in st["samples"] if not (os.path.exists(s["r1"]) and os.path.exists(s["r2"]))]
    return {"relinked": fixed, "still_missing": missing}


def remove_sample(st, sid):
    st["samples"] = [s for s in st["samples"] if s["id"] != sid]
    return save(st)


# ------------------------------------------------------------------ libraries
def library_look(path):
    path = _allowed(path)
    if not os.path.isfile(path):
        raise UserError("That file doesn't exist: %s" % path)
    try:
        d, rows = libmod.peek(path, 5)
        r = libmod.resolve({"path": path})
    except libmod.LibraryError as e:
        raise UserError(str(e))
    data = rows[1:] if r["header"] else rows
    cols = []
    for i, c in enumerate(r["columns"]):
        ex = data[0][i] if data and len(data[0]) > i else ""
        cols.append({"value": c if r["header"] else i, "label": (c if r["header"] else "Column %d" % (i + 1)), "example": ex[:36]})
    guess_id = next((c["value"] for i, c in enumerate(cols) if i != r["seq_idx"] and not libmod.DNA_RE.match(c["example"])), None)
    return {"path": path, "header": r["header"], "columns": cols, "seq_col": cols[r["seq_idx"]]["value"], "id_col": guess_id}


def library_add(st, path, seq_col, id_col=None, library_id=None, name=None):
    """Add a library FILE. Without library_id it starts a new library; with it, the file joins that library
    (a library can be several files, e.g. two halves of one pool)."""
    path = _allowed(path)
    spec = {"path": path, "seq_col": seq_col, "id_col": id_col}
    try:
        libmod.resolve(spec)
    except libmod.LibraryError as e:
        raise UserError(str(e))
    if any(f["path"] == path for l in st["libraries"] for f in l["files"]):
        raise UserError("That library file is already in this project.")
    n = dup_names = 0
    bad = False
    names = set()
    for seq, lid in libmod.iter_entries(spec):          # one pass: count, check characters and duplicate names
        n += 1
        if not bad and not DNA.match(seq.upper()):
            bad = True
        if lid is not None:
            if lid in names:
                dup_names += 1
            names.add(lid)
    if n == 0:
        raise UserError("That library file has no sequences in the chosen column.")
    entry = {"path": path, "file": os.path.basename(path), "seq_col": seq_col, "id_col": id_col, "n": n,
             "warnings": (["Some sequences contain letters other than A, C, G, T, N."] if bad else []) +
             (["%d sequence names appear more than once." % dup_names] if dup_names else [])}
    lib = next((l for l in st["libraries"] if l["id"] == library_id), None) if library_id else None
    if library_id and lib is None:
        raise UserError("That library was removed.")
    if lib is None:
        taken = {l["name"].lower() for l in st["libraries"]}
        name = (name or "").strip() or "Library %d" % st["next_lib"]
        if name.lower() in taken:
            raise UserError("There is already a library called '%s'." % name)
        lib = _lib_defaults({"id": "lib%d" % st["next_lib"], "name": name, "files": []}, st)
        st["next_lib"] += 1
        st["libraries"].append(lib)
        if len(st["libraries"]) == 1:                    # with a single library every sample uses it
            for smp in st["samples"]:
                smp["library"] = lib["id"]
    lib["files"].append(entry)
    save(st)
    return lib


def library_remove(st, lib_id, path=None):
    """Remove one file from a library (path given) or the whole library. A library left without files is removed."""
    for l in st["libraries"]:
        if l["id"] == lib_id and path:
            l["files"] = [f for f in l["files"] if f["path"] != path]
    st["libraries"] = [l for l in st["libraries"] if l["files"] and not (l["id"] == lib_id and not path)]
    alive = {l["id"] for l in st["libraries"]}
    for smp in st["samples"]:
        if smp["library"] not in alive:
            smp["library"] = None
    return save(st)



def _lib_defaults(lib, st=None):
    """Every library has its own two kinds of adapters:
       adapters: what cutadapt trims off the READS (5' and 3');
       own:      what the sequences in the LIBRARY FILE start and end with (mode 'have' or 'none')."""
    old_a, old_o = (st or {}).get("adapters") or {}, (st or {}).get("lib_adapters") or {}
    lib.setdefault("adapters", {"five": old_a.get("five", ""), "three": old_a.get("three", "")})
    lib.setdefault("own", {"mode": old_o.get("mode", "have"), "start": old_o.get("start", ""), "end": old_o.get("end", "")})
    return lib


def _lib(st, lib_id):
    lib = next((l for l in st["libraries"] if l["id"] == lib_id), None)
    if lib is None:
        raise UserError("That library was removed.")
    return _lib_defaults(lib, st)


def _clean(x):
    return re.sub(r"\s+", "", str(x or "")).upper()


def set_library(st, lib_id, name=None, adapters=None, own=None):
    """Change one library's name, its read adapters (cutadapt) or the adapters inside its file."""
    lib = _lib(st, lib_id)
    if name is not None:
        name = name.strip()
        if not name:
            raise UserError("A library needs a name.")
        if any(l["name"].lower() == name.lower() and l["id"] != lib_id for l in st["libraries"]):
            raise UserError("There is already a library called '%s'." % name)
        lib["name"] = name
    if adapters is not None:
        a = {"five": _clean(adapters.get("five", lib["adapters"]["five"])), "three": _clean(adapters.get("three", lib["adapters"]["three"]))}
        if not DNA.match(a["five"]) or not DNA.match(a["three"]):
            raise UserError("%s: adapters may only contain the letters A, C, G, T and N." % lib["name"])
        lib["adapters"] = a
    if own is not None:
        o = dict(lib["own"], **own)
        o["start"], o["end"] = _clean(o["start"]), _clean(o["end"])
        if o["mode"] not in ("have", "none"):
            raise UserError("Choose whether the library sequences have adapters.")
        if not DNA.match(o["start"]) or not DNA.match(o["end"]):
            raise UserError("%s: adapters may only contain the letters A, C, G, T and N." % lib["name"])
        lib["own"] = o
    return save(st)


def library_detect(st, lib_id):
    """The start and end sequence shared by every sequence of ONE library, across all of its files."""
    lib = _lib(st, lib_id)
    r = libmod.detect_ends([{"path": f["path"], "seq_col": f["seq_col"]} for f in lib["files"]])
    start, end = (r["start"] or {}).get("sequence", ""), (r["end"] or {}).get("sequence", "")
    if len(start) < 6 and len(end) < 6:
        return {"found": False, "start": "", "end": "",
                "message": "The sequences in %s don't share a common start or end. They probably have no adapters." % lib["name"]}
    lib["own"].update(mode="have", start=start if len(start) >= 6 else "", end=end if len(end) >= 6 else "")
    save(st)
    n = len(lib["files"])
    return {"found": True, "start": lib["own"]["start"], "end": lib["own"]["end"],
            "message": "Every sequence in %s starts and ends with these." % ("this library" if n == 1 else "all %d files of this library" % n)}


# ------------------------------------------------------------------ settings
def stages():
    """The pipeline described for the user: tool, title, objective, result (from pipeline.yaml)."""
    return [{k: " ".join(str(st.get(k, "")).split()) for k in ("tool", "title", "objective", "result")} for st in manifest.load().get("stages") or []]


def presets():
    from ngsflow import nb
    return [{"label": k, "five": v["five_prime_flank"], "three": v["three_prime_flank"], "mode": v.get("mode", "pear"),
             "either": bool(v.get("either_orientation"))} for k, v in nb.adapter_presets().items()]



# Expert options. The defaults are the lab's standard commands:
#   pear -j N -f R1 -r R2 -o OUT        cutadapt -g FIVE...THREE -e 0.20 -o OUT IN
# A flag is only added to a command when its value differs from the program's own default.
ADVANCED = {"error_rate": 0.2, "read_trim_start": 0, "read_trim_end": 0, "keep_intermediate": False,
            "pear_min_overlap": 10, "pear_min_length": 50, "pear_max_length": 0, "pear_quality": 0, "pear_pvalue": 0.01, "pear_extra": "",
            "cut_min_overlap": "", "cut_discard": False, "cut_min_length": 0, "cut_max_length": 0, "cut_quality": 0, "cut_extra": ""}
PEAR_PVALUES = (0.0001, 0.001, 0.01, 0.05, 1.0)
RESERVED = {"pear": {"-f", "-r", "-o", "-j", "--forward-fastq", "--reverse-fastq", "--output", "--threads"},
            "cut": {"-o", "-p", "-j", "--output", "--paired-output", "--cores"}}


def _adv(st):
    """Advanced settings with defaults filled in (projects made before an option existed keep working)."""
    st["advanced"] = dict(ADVANCED, **(st.get("advanced") or {}))
    return st["advanced"]


def _extra(text, which):
    import shlex
    try:
        args = shlex.split(text or "")
    except ValueError:
        raise UserError("The extra options have an unclosed quote.")
    bad = [a for a in args if a.split("=")[0] in RESERVED[which]]
    if bad:
        raise UserError("The tool sets %s itself (input, output and processor count), so it can't go in the extra options." % ", ".join(bad))
    return args


def pear_args(adv):
    out = []
    for key, flag, default in (("pear_min_overlap", "-v", 10), ("pear_min_length", "-n", 50), ("pear_max_length", "-m", 0), ("pear_quality", "-q", 0)):
        if int(adv[key]) != default:
            out += [flag, str(int(adv[key]))]
    if float(adv["pear_pvalue"]) != 0.01:
        out += ["-p", "%g" % float(adv["pear_pvalue"])]
    return out + _extra(adv["pear_extra"], "pear")


def cutadapt_extra(adv):
    out = []
    for key, flag in (("cut_min_length", "-m"), ("cut_max_length", "-M"), ("cut_quality", "-q")):
        if int(adv[key]):
            out += [flag, str(int(adv[key]))]
    return out + _extra(adv["cut_extra"], "cut")


def commands(st):
    """The PEAR and cutadapt command lines this project will run, one pair per library (shown on Review)."""
    from ngsflow import construct
    a, adv = st["adapters"], _adv(st)
    out = []
    for l in st["libraries"]:
        ra = l.get("adapters") or {}
        cfg = {"construct": {"five_prime_flank": ra.get("five", ""), "three_prime_flank": ra.get("three", ""), "either_orientation": bool(a["either"]),
                             "error_rate": adv["error_rate"], "discard_untrimmed": adv["cut_discard"], "min_overlap": adv["cut_min_overlap"]},
               "merge": {"mode": a["mode"], "cutadapt_extra_args": cutadapt_extra(adv)}}
        lines = []
        if a["mode"] == "paired":
            args, _ = construct.cutadapt_paired_args(cfg)
            lines.append(("cutadapt", "cutadapt -j 4 %s -o SAMPLE_R1.cut.fastq -p SAMPLE_R2.cut.fastq SAMPLE_R1.fastq.gz SAMPLE_R2.fastq.gz" % " ".join(args)) if args
                         else ("cutadapt", "This way of handling read pairs needs both read adapters."))
        else:
            if a["mode"] == "pear":
                lines.append(("PEAR", " ".join(["pear -j 4 -f SAMPLE_R1.fastq.gz -r SAMPLE_R2.fastq.gz -o SAMPLE"] + pear_args(adv))))
            args, _ = construct.cutadapt_args(cfg)
            src = "SAMPLE.assembled.fastq" if a["mode"] == "pear" else "SAMPLE_R1.fastq.gz"
            lines.append(("cutadapt", "cutadapt -j 4 %s -o SAMPLE.cutadapt.fastq %s" % (" ".join(args), src)) if args
                         else ("cutadapt", "The read adapters for this library are not set yet."))
        out.append({"library": l["name"], "lines": [{"program": p, "text": t} for p, t in lines]})
    return out


def set_settings(st, adapters=None, lib_adapters=None, advanced=None, account=None):
    """Settings that apply to the whole project: how read pairs are handled, strand, advanced values, allocation.
    (Adapters belong to each library: see set_library. five/three given here are applied to every library.)"""
    if adapters is not None:
        a = dict(st["adapters"], **adapters)
        if a["mode"] not in MODES:
            raise UserError("Unknown read-pair setting.")
        st["adapters"] = a
        if "five" in adapters or "three" in adapters:
            for l in st["libraries"]:
                set_library(st, l["id"], adapters={k: adapters[k] for k in ("five", "three") if k in adapters})
    if lib_adapters is not None:
        for l in st["libraries"]:
            set_library(st, l["id"], own=lib_adapters)
    if advanced is not None:
        v = dict(_adv(st), **{k: x for k, x in advanced.items() if k in ADVANCED})
        whole = ("read_trim_start", "read_trim_end", "pear_min_overlap", "pear_min_length", "pear_max_length", "pear_quality",
                 "cut_min_length", "cut_max_length", "cut_quality")
        try:
            v["error_rate"], v["pear_pvalue"] = float(v["error_rate"]), float(v["pear_pvalue"])
            for k in whole:
                v[k] = int(v[k] or 0)
            v["cut_min_overlap"] = "" if v["cut_min_overlap"] in ("", None) else int(v["cut_min_overlap"])
        except (TypeError, ValueError):
            raise UserError("Advanced settings must be numbers.")
        if not 0 <= v["error_rate"] <= 0.3:
            raise UserError("Allowed adapter mismatch must be between 0 and 0.3.")
        if any(v[k] < 0 for k in whole):
            raise UserError("Advanced settings can't be negative.")
        if v["pear_pvalue"] not in PEAR_PVALUES:
            raise UserError("PEAR accepts only these p-values: %s." % ", ".join("%g" % x for x in PEAR_PVALUES))
        if v["pear_min_overlap"] < 1:
            raise UserError("PEAR's minimum overlap must be at least 1.")
        if v["cut_min_overlap"] != "" and v["cut_min_overlap"] < 1:
            raise UserError("cutadapt's minimum overlap must be at least 1, or empty for automatic.")
        if v["cut_max_length"] and v["cut_max_length"] < v["cut_min_length"]:
            raise UserError("The longest read to keep can't be shorter than the shortest.")
        v["pear_extra"], v["cut_extra"] = str(v["pear_extra"] or "").strip(), str(v["cut_extra"] or "").strip()
        _extra(v["pear_extra"], "pear"), _extra(v["cut_extra"], "cut")
        v["keep_intermediate"], v["cut_discard"] = bool(v["keep_intermediate"]), bool(v["cut_discard"])
        st["advanced"] = v
    if account is not None:
        if account not in slurm.accounts():
            raise UserError("You can't use allocation %s." % account)
        st["account"] = account
    return save(st)


# ------------------------------------------------------------------ validation + materialize
def problems(st, for_check=False):
    """Plain-language list of what still stops a run: [{level, text, step}]."""
    out = []
    add = lambda level, text, step: out.append({"level": level, "text": text, "step": step})
    used = [s for s in st["samples"] if s["use"]]
    if not st["account"]:
        add("error", "No allocation is set for this project.", "welcome")
    from ngsflow import tools as toolmod
    for prog, how in toolmod.missing(manifest.load().get("tools_listed")):
        add("error", "The program %s was not found on this computer. %s" % (prog, how), "welcome")
    if not used:
        add("error", "No samples are selected. Add your sequencing files first.", "data")
    if not st["libraries"]:
        add("error", "Add a reference library.", "experiment")
    no_lib = [s["name"] for s in used if not s["library"]]
    if st["libraries"] and no_lib:
        add("error", "%d sample(s) have no library yet: %s." % (len(no_lib), ", ".join(no_lib[:6]) + ("…" if len(no_lib) > 6 else "")), "experiment")
    in_use = [_lib_defaults(l, st) for l in st["libraries"] if any(s["library"] == l["id"] for s in used)]
    if not for_check:
        for l in in_use:
            a = l["adapters"]
            if not (a["five"] or a["three"]):
                add("error", "%s: enter the adapters to trim from the reads (or run the read check: it suggests them)." % l["name"], "quality")
            elif st["adapters"]["mode"] == "paired" and not (a["five"] and a["three"]):
                add("error", "%s: when the reads don't overlap, both read adapters are needed." % l["name"], "quality")
        chk = st.get("check") or {}
        if chk.get("setup") != setup_hash(st):
            add("warn", "The read check hasn't been run for these settings. It will run first as a safety gate.", "quality")
    for s in used:
        for k in ("r1", "r2"):
            if not os.path.exists(s[k]):
                add("error", "Sample %s: file not found: %s" % (s["name"], s[k]), "data")
    for l in st["libraries"]:
        for f in l["files"]:
            if not os.access(f["path"], os.R_OK):
                add("error", "Library file can't be read: %s" % f["path"], "experiment")
    return out


def setup_hash(st):
    import hashlib
    key = [st["adapters"].get("mode"), st["adapters"].get("either"), _adv(st),
           [(l["id"], l.get("adapters"), l.get("own"), [(f["path"], f["seq_col"], f["id_col"]) for f in l["files"]]) for l in st["libraries"]],
           sorted((s["id"], s["r1"], s["library"]) for s in st["samples"] if s["use"])]
    return hashlib.sha1(json.dumps(key, sort_keys=True).encode()).hexdigest()[:16]


def materialize(st):
    """Write samples.csv and project.yaml for the engine. Returns the project.yaml path."""
    import csv
    d = st["dir"]
    a, adv = st["adapters"], _adv(st)
    m = manifest.load()
    sets = {}
    stems = set()
    for l in st["libraries"]:
        _lib_defaults(l, st)
        la, ra = l["own"], l["adapters"]
        specs = []
        for f in l["files"]:
            stem = re.sub(r"\.(csv|tsv|txt)(\.gz)?$", "", f["file"])
            n = 2
            while stem in stems:                             # QC columns and plots are labelled by file name
                stem = "%s_%d" % (re.sub(r"\.(csv|tsv|txt)(\.gz)?$", "", f["file"]), n)
                n += 1
            stems.add(stem)
            spec = {"path": f["path"], "seq_col": f["seq_col"], "id_col": f["id_col"], "name": stem}
            if la["mode"] == "none":
                spec.update(trim_start=0, trim_end=0)        # use each library sequence exactly as it is
            elif la["start"] or la["end"]:
                spec.update(strip_5p=la["start"], strip_3p=la["end"])
            specs.append(spec)
        sets[l["id"]] = {"five_prime_flank": ra["five"], "three_prime_flank": ra["three"], "mode": a["mode"],
                         "either_orientation": bool(a["either"]), "error_rate": adv["error_rate"],
                         "discard_untrimmed": adv["cut_discard"], "min_overlap": adv["cut_min_overlap"] or None, "cutadapt_extra_args": cutadapt_extra(adv),
                         "read_trim_start": adv["read_trim_start"], "read_trim_end": adv["read_trim_end"], "libraries": specs}
    used = [s for s in st["samples"] if s["use"]]
    with open(os.path.join(d, "samples.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample_id", "name", "group", "role", "adapters", "r1", "r2"])
        for s in used:
            w.writerow([s["id"], s["name"], s.get("group", ""), "", s["library"] or "", s["r1"], s["r2"]])
    hours = max(_hours(step["slurm"]["time"]) for step in manifest.chain(m))
    cfg = {"project": re.sub(r"\W+", "_", st["name"]),
           "slurm": {"account": st["account"], "partition": slurm.suggest_partition(st["account"], hours) or "short"},
           "tools": {"python": runner._python(), "env_setup": []},
           "fastq_dir": d, "samples_csv": os.path.join(d, "samples.csv"), "adapter_sets": sets,
           "merge": {"keep_intermediate": adv["keep_intermediate"], "pear_args": pear_args(adv)}, "count": {}, "check": {"reads": 20000},
           "rename": {s["id"]: s["name"] for s in used}}
    path = os.path.join(d, "project.yaml")
    with open(path, "w") as fh:
        yaml.safe_dump(cfg, fh, sort_keys=False)
    config.load(path)                                        # fail early, in words, if anything is off
    return path


def _hours(t):
    return slurm._hours(t)


# ------------------------------------------------------------------ check, review, run
def start_check(st):
    errs = [p for p in problems(st, for_check=True) if p["level"] == "error"]
    if errs:
        raise UserError(errs[0]["text"])
    run_dir, jobs = runner.start(materialize(st), run_id=time.strftime("check_%Y%m%d_%H%M%S"), only=["prepare", "check"])
    st["check"] = {"run_dir": run_dir, "setup": setup_hash(st), "time": time.strftime("%Y-%m-%d %H:%M")}
    save(st)
    return st["check"]


def check_status(st):
    chk = st.get("check")
    if not chk or not os.path.isdir(chk["run_dir"]):
        return {"state": "none"}
    status = runner.status(chk["run_dir"])
    out = {"state": status["state"], "steps": status["steps"], "time": chk["time"], "stale": chk["setup"] != setup_hash(st)}
    cj = os.path.join(chk["run_dir"], "ngsflow_out", "check", "check.json")
    if os.path.exists(cj):
        rep = json.load(open(cj))
        names = {s["id"]: s["name"] for s in st["samples"]}
        libs = {s["id"]: s["library"] for s in st["samples"]}
        libnames = {l["id"]: l["name"] for l in st["libraries"]}
        for r in rep["samples"]:
            r["name"] = names.get(r["sample"], r["sample"])
            r["library_id"] = libs.get(r["sample"])
            r["library_name"] = libnames.get(r["library_id"], "")
            r["library_pct"] = round(sum(v for k, v in r.items() if k.endswith("_match_pct")), 1) if any(k.endswith("_match_pct") for k in r) else None
        out.update(verdict=rep["verdict"], problems=rep["problems"], samples=rep["samples"])
        out["state"] = "done" if rep["verdict"] != "fail" else "failed"
    elif status["state"] == "failed":
        out["explain"] = explain(chk["run_dir"], status)
    return out


def review(st):
    m = manifest.load()
    used = [s for s in st["samples"] if s["use"]]
    probs = problems(st)
    biggest = max([s["bytes"] for s in used] or [0])
    mreads = biggest / 80e6                                   # about 80 bytes of .gz per read pair
    minutes = max(3, int(math.ceil(mreads * 1.5 + 3)))        # merge ~1 min per million pairs, count ~half that, plus overhead
    hours = max(_hours(step["slurm"]["time"]) for step in manifest.chain(m))
    return {"problems": probs, "ready": not any(p["level"] == "error" for p in probs),
            "samples": len(used), "files": 2 * len(used), "gigabytes": round(sum(s["bytes"] for s in used) / 1e9, 2),
            "account": st["account"], "partition": slurm.suggest_partition(st["account"], hours) or "short",
            "minutes": minutes, "libraries": [{"name": l["name"], "files": [f["file"] for f in l["files"]], "samples": sum(1 for s in used if s["library"] == l["id"])} for l in st["libraries"]],
            "plan": [{"name": s["name"], "label": s.get("label", s["name"]), "per_sample": bool(s.get("per_sample"))} for s in manifest.chain(m)],
            "stages": stages(), "commands": commands(st), "folder": os.path.join(st["dir"], "runs")}


def scripts(st):
    """Dry run: the exact job scripts, nothing submitted (PRD P6)."""
    run_dir, jobs = runner.start(materialize(st), run_id="dryrun_%d" % time.time(), dry_run=True)
    out = [{"step": j["step"], "text": open(j["script"]).read()} for j in jobs]
    import shutil
    shutil.rmtree(run_dir, ignore_errors=True)
    return out


def start_run(st):
    errs = [p for p in problems(st) if p["level"] == "error"]
    if errs:
        raise UserError(errs[0]["text"])
    run_dir, jobs = runner.start(materialize(st), run_id=time.strftime("run_%Y%m%d_%H%M%S"))
    st["runs"].append({"run_dir": run_dir, "time": time.strftime("%Y-%m-%d %H:%M"), "setup": setup_hash(st), "samples": sum(1 for s in st["samples"] if s["use"])})
    save(st)
    return {"run_dir": run_dir}


def _run_dir(st, run_dir=None):
    known = [r["run_dir"] for r in st["runs"]]
    if not known:
        raise UserError("This project has no runs yet.")
    if run_dir and run_dir not in known:
        raise UserError("That run doesn't belong to this project.")
    return run_dir or known[-1]


FAILURES = {"OUT_OF_MEMORY": ("The job ran out of memory.", "memory"), "TIMEOUT": ("The job ran out of time.", "time"),
            "NODE_FAIL": ("The computer it ran on had a problem. This is not your fault.", "retry"),
            "PREEMPTED": ("The cluster needed the node for another job.", "retry"),
            "CANCELLED": ("The job was cancelled.", "retry")}


def explain(run_dir, status):
    """One plain sentence about why a run failed, a suggested fix, and the end of the log for whoever supports the user."""
    failed = next((s for s in status["steps"] if s["state"] == "failed"), None)
    if not failed:
        return None
    text, fix = "The step stopped with an error.", "retry"
    for state in failed.get("slurm_states", []):
        if state in FAILURES:
            text, fix = FAILURES[state]
    logdir = os.path.join(run_dir, "ngsflow_out", "logs")
    tail, logfile = "", None
    if os.path.isdir(logdir):
        errs = sorted((f for f in os.listdir(logdir) if f.startswith(failed["step"] + "_") and f.endswith(".err")),
                      key=lambda f: os.path.getmtime(os.path.join(logdir, f)))
        nonempty = [f for f in errs if os.path.getsize(os.path.join(logdir, f))]
        if nonempty:
            logfile = os.path.join(logdir, nonempty[-1])
            tail = "".join(open(logfile, errors="replace").readlines()[-15:])
            low = tail.lower()
            if "no space left" in low or "disk quota" in low:
                text, fix = "The disk is full or over its quota.", "space"
            elif re.search(r"no such file or directory: '[\w.\-]+'\s*$", low.strip()) or "command not found" in low:
                prog = re.search(r"directory: '([\w.\-]+)'", tail)
                text, fix = "A program the pipeline needs is not installed%s. Please tell whoever maintains the tool." % (
                    " (%s)" % prog.group(1) if prog else ""), "support"
            elif "no such file" in low or "permission denied" in low:
                text, fix = "A file could not be found or opened.", "files"
            elif "memoryerror" in low or "oom" in low:
                text, fix = FAILURES["OUT_OF_MEMORY"]
    if failed["step"] == "check":
        cj = os.path.join(run_dir, "ngsflow_out", "check", "check.json")
        if os.path.exists(cj):
            probs = json.load(open(cj)).get("problems") or []
            if probs:
                text, fix = "The read check found a problem: " + probs[0], "settings"
    return {"step": failed["step"], "label": failed["label"], "text": text, "fix": fix, "log": tail, "logfile": logfile,
            "done": failed["done"], "total": failed["total"]}


def run_status(st, run_dir=None):
    run_dir = _run_dir(st, run_dir)
    status = runner.status(run_dir)
    names = {s["id"]: s["name"] for s in st["samples"]}
    qc = os.path.join(run_dir, "ngsflow_out", "qc")
    counting = []
    if os.path.isdir(qc):
        for f in sorted(os.listdir(qc)):
            if f.endswith(".count.progress") and not os.path.exists(os.path.join(qc, f[:-len(".progress")] + ".json")):
                try:
                    done, total = open(os.path.join(qc, f)).read().split()[:2]
                    sid = f[:-len(".count.progress")]
                    counting.append({"name": names.get(sid, sid), "done": int(done), "total": int(total)})
                except Exception:
                    pass
    status.update(run_dir=run_dir, counting=counting, explain=explain(run_dir, status) if status["state"] == "failed" else None,
                  report=os.path.exists(os.path.join(run_dir, "ngsflow_out", "reports", "run_report.html")))
    return status


def cancel_run(st, run_dir=None):
    return {"cancelled": runner.cancel(_run_dir(st, run_dir))}


def resume_run(st, run_dir=None, more=None):
    """Retry what didn't finish. more='memory' / 'time' doubles that resource for the failed step first (PRD P5)."""
    run_dir = _run_dir(st, run_dir)
    if more in ("memory", "time"):
        status = runner.status(run_dir)
        failed = next((s for s in status["steps"] if s["state"] == "failed"), None)
        if failed:
            p = os.path.join(run_dir, "project.yaml")
            cfg = yaml.safe_load(open(p))
            step = next(s for s in manifest.load()["steps"] if s["name"] == failed["step"])
            res = dict(step["slurm"], **(cfg["slurm"].get(failed["step"]) or {}))
            res.pop("scale", None)
            if more == "memory":
                num = float(re.match(r"[\d.]+", str(res["mem"])).group())
                res["mem"] = "%dG" % int(math.ceil(num * 2))
            else:
                h = min(_hours(res["time"]) * 2, 48)
                res["time"] = "%d:00:00" % int(math.ceil(h))
                if h > 4 and cfg["slurm"].get("partition") == "short":
                    res["partition"] = slurm.suggest_partition(cfg["slurm"]["account"], h) or "normal"
            cfg["slurm"][failed["step"]] = res
            yaml.safe_dump(cfg, open(p, "w"), sort_keys=False)
    jobs = runner.resume(run_dir)
    return {"resubmitted": [{"step": j["step"], "tasks": j["tasks"]} for j in jobs]}


REPORT_FILE = re.compile(r"^[\w.\-]+\.(csv|png|pdf|html|txt)$")
PLOTS = [("read_funnel", "Where the reads went", "Read pairs from the sequencer, how many PEAR merged, how many had the adapters found by cutadapt, and how many matched your library.", "read_funnel.csv"),
         ("percent_matching", "Percent matching", "How much of the sequencing is our library? Reads that match a library sequence divided by all reads after PEAR and cutadapt. Stacked by library file.", "percent_matching.csv"),
         ("library_coverage", "Library coverage", "How much of our library did we see? Library sequences seen at least once divided by the sequences in the library. Sequencing deeper raises coverage; it hardly changes matching.", "library_coverage_pooled.csv"),
         ("sequencing_depth", "Sequencing depth per sample", "Each sample's share of all read pairs in this run.", None),
         ("read_lengths", "Read lengths", "Lengths after PEAR and cutadapt, for reads that match the library and reads that do not. Dotted lines mark the commonest library lengths.", "read_lengths_most_common.csv"),
         ("unmatched_translated", "Unmatched reads, translated", "Each unmatched read is translated to protein. Synonymous means the DNA differs from the library but the protein is identical to a library sequence.", "unmatched_translated.csv")]


def _reports_dir(st, run_dir=None):
    return os.path.join(_run_dir(st, run_dir), "ngsflow_out", "reports")


def report_path(st, run_dir=None):
    d = _run_dir(st, run_dir)
    for p in (os.path.join(d, "ngsflow_out", "reports", "run_report.html"), os.path.join(d, "ngsflow_out", "report.html")):
        if os.path.exists(p):
            return p
    raise UserError("This run has no report yet.")


def report_file(st, run_dir, name):
    """Path of one file in the run's reports folder (or run.json). Only plain file names are accepted."""
    if name == "run.json":
        p = os.path.join(_run_dir(st, run_dir), "run.json")
    elif REPORT_FILE.match(name or ""):
        p = os.path.join(_reports_dir(st, run_dir), name)
    else:
        raise UserError("That file can't be opened here.")
    if not os.path.exists(p):
        raise UserError("That file doesn't exist for this run.")
    return p


def results(st, run_dir=None):
    """What the Results screen shows for one run."""
    run_dir = _run_dir(st, run_dir)
    d = os.path.join(run_dir, "ngsflow_out", "reports")
    have = set(os.listdir(d)) if os.path.isdir(d) else set()
    sections = [{"key": k, "title": t, "lead": lead, "plot": k + ".png" in have, "table": tab if tab in have else None} for k, t, lead, tab in PLOTS]
    extra = sorted(f for f in have if f.endswith(".csv") and not any(f == x[3] for x in PLOTS))
    return {"run_dir": run_dir, "ready": "run_report.html" in have, "sections": sections,
            "combined": [f for f in extra if f.startswith("combined_counts_")],
            "other_tables": [f for f in extra if not f.startswith("combined_counts_")],
            "methods": open(os.path.join(d, "methods.txt")).read().strip() if "methods.txt" in have else "",
            "has_run_json": os.path.exists(os.path.join(run_dir, "run.json"))}


_TABLE_CACHE = {}


def table(st, run_dir, name, q="", sort=None, desc=False, page=0, size=50):
    """Search, sort and page through one report table on the server (the combined counts can have a million rows)."""
    path = report_file(st, run_dir, name)
    if not name.endswith(".csv"):
        raise UserError("That is not a table.")
    key = (path, os.path.getmtime(path))
    if _TABLE_CACHE.get("key") != key:
        import csv
        with open(path, newline="") as fh:
            rows = list(csv.reader(fh))
        _TABLE_CACHE.update(key=key, header=rows[0] if rows else [], rows=rows[1:])
    header, rows = _TABLE_CACHE["header"], _TABLE_CACHE["rows"]
    q = (q or "").strip().lower()
    if q:
        rows = [r for r in rows if any(q in c.lower() for c in r)]
    if sort in header:
        i = header.index(sort)

        def num(r):
            try:
                return (0, float(r[i]))
            except (ValueError, IndexError):
                return (1, 0.0)
        numeric = sum(1 for r in rows[:200] if num(r)[0] == 0) > 0.8 * min(len(rows), 200) if rows else False
        rows = sorted(rows, key=(num if numeric else (lambda r: r[i].lower() if len(r) > i else "")), reverse=bool(desc))
    size = max(10, min(int(size or 50), 200))
    page = max(0, int(page or 0))
    return {"header": header, "rows": rows[page * size:(page + 1) * size], "total": len(rows), "page": page, "size": size}


def rerun(st, run_dir=None):
    """Start a new run from an earlier run's run.json: same files, same settings."""
    src = _run_dir(st, run_dir)
    if not os.path.exists(os.path.join(src, "run.json")):
        raise UserError("That run has no run.json, so it can't be repeated exactly.")
    new_dir, jobs = runner.rerun(src)
    old = next(r for r in st["runs"] if r["run_dir"] == src)
    st["runs"].append({"run_dir": new_dir, "time": time.strftime("%Y-%m-%d %H:%M"), "setup": old.get("setup"), "samples": old.get("samples"),
                       "rerun_of": os.path.basename(src)})
    save(st)
    return {"run_dir": new_dir}


def public(st):
    """The project as the page needs it."""
    for l in st["libraries"]:
        _lib_defaults(l, st)
    return {"name": st["name"], "dir": st["dir"], "account": st["account"], "samples": st["samples"], "libraries": st["libraries"],
            "adapters": st["adapters"], "lib_adapters": st["lib_adapters"], "advanced": _adv(st),
            "runs": st["runs"], "has_check": bool(st.get("check")), "modes": MODES, "base": base_dir()}
