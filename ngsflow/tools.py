"""Where the outside programs (PEAR, cutadapt) live.

Nothing here is tied to one person's account. For each program the first of these that exists is used:
  1. the environment variable NGS_STUDIO_PEAR / NGS_STUDIO_CUTADAPT
  2. the locations listed under `tools:` in pipeline.yaml (one path or a list)
  3. this tool's own environment (env/bin), which install/install.sh builds
  4. your PATH, then ~/.local/bin
The pipeline was validated with PEAR 0.9.11 and cutadapt 4.2; every run records the versions it used in run.json."""
import os
import shutil

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROGRAMS = ("pear", "cutadapt")
HELP = {"pear": "PEAR is free for academic use but may not be redistributed: download PEAR 0.9.11 from https://www.h-its.org/software/pear-paired-end-read-merger/ "
                "and put its location under tools: pear: in pipeline.yaml.",
        "cutadapt": "Run install/install.sh again (it installs cutadapt 4.2 into this tool's environment), or put its location under tools: cutadapt: in pipeline.yaml."}


def _ok(p):
    return bool(p) and os.path.isfile(p) and os.access(p, os.X_OK)


def candidates(name, listed=None):
    listed = [listed] if isinstance(listed, str) else list(listed or [])
    out = [os.environ.get("NGS_STUDIO_" + name.upper())] + [os.path.expanduser(str(p)) for p in listed]
    out += [os.path.join(REPO, "env", "bin", name), shutil.which(name), os.path.expanduser(os.path.join("~", ".local", "bin", name))]
    return [p for p in out if p]


def find(name, listed=None):
    """Full path of the program, or None when it is nowhere to be found."""
    for p in candidates(name, listed):
        if _ok(p):
            return os.path.abspath(p)
    return None


def resolve(listed=None):
    """{'pear': path, 'cutadapt': path, ...}. A program that can't be found keeps its bare name, so a run fails with a clear message."""
    listed = dict(listed or {})
    out = {k: v for k, v in listed.items() if k not in PROGRAMS}
    for name in PROGRAMS:
        out[name] = find(name, listed.get(name)) or name
    return out


def missing(listed=None):
    """[(program, how to get it)] for programs that were not found."""
    r = resolve(listed)
    return [(n, HELP[n]) for n in PROGRAMS if not os.path.isabs(r[n])]
