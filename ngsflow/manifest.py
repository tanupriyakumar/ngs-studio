"""Load and validate pipeline.yaml, the step manifest that the runner (and later the GUI forms) are built from."""
import os
import re

import yaml

from . import tools

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT = os.path.join(REPO, "pipeline.yaml")
PLACEHOLDERS = {"python", "project_yaml", "array_index", "run_dir", "spec_json"}
PARAM_TYPES = {"int", "float", "bool", "dna", "choice", "library_list", "sample", "sample_list", "text"}


class ManifestError(Exception):
    pass


def load(path=None):
    path = path or DEFAULT
    with open(path) as fh:
        m = yaml.safe_load(fh) or {}
    errors = []
    steps = m.get("steps")
    if not isinstance(steps, list) or not steps:
        raise ManifestError("%s: 'steps' must be a non-empty list" % path)
    seen = set()
    for i, st in enumerate(steps):
        name = st.get("name")
        where = "step %d (%s)" % (i + 1, name or "unnamed")
        if not name or not re.match(r"^[a-z][a-z0-9_]*$", str(name)):
            errors.append("%s: 'name' must be lower-case letters, digits and _" % where)
        elif name in seen:
            errors.append("%s: duplicate step name" % where)
        seen.add(name)
        cmd = st.get("command")
        if not cmd:
            errors.append("%s: missing 'command'" % where)
        else:
            unknown = set(re.findall(r"\{(\w+)\}", cmd)) - PLACEHOLDERS
            if unknown:
                errors.append("%s: unknown placeholder(s) in command: %s" % (where, ", ".join(sorted(unknown))))
            if st.get("per_sample") and "{array_index}" not in cmd:
                errors.append("%s: a per_sample step needs {array_index} in its command" % where)
        res = st.get("slurm") or {}
        for k in ("cpus", "mem", "time"):
            if k not in res:
                errors.append("%s: slurm.%s is required (the tool never relies on scheduler defaults)" % (where, k))
        if "time" in res and not re.match(r"^(\d+-)?\d{1,2}:\d{2}:\d{2}$", str(res["time"])):
            errors.append("%s: slurm.time must look like H:MM:SS or D-HH:MM:SS" % where)
        for prm in st.get("parameters") or []:
            if not prm.get("key") or not prm.get("label"):
                errors.append("%s: every parameter needs a 'key' and a plain-language 'label'" % where)
            if prm.get("type") not in PARAM_TYPES:
                errors.append("%s: parameter %s has unknown type %r" % (where, prm.get("key"), prm.get("type")))
            if prm.get("type") == "choice" and not prm.get("choices"):
                errors.append("%s: parameter %s is a choice without 'choices'" % (where, prm.get("key")))
    if errors:
        raise ManifestError("%s is not valid:\n  - %s" % (path, "\n  - ".join(errors)))
    m["_path"] = os.path.abspath(path)
    m["tools_listed"] = m.get("tools") or {}
    m["tools"] = tools.resolve(m["tools_listed"])        # found on this machine, not tied to one account
    return m


def chain(m):
    """The steps of a normal run, in order (skips proposed and on-request steps)."""
    return [s for s in m["steps"] if s.get("status") != "proposed" and not s.get("on_request")]
