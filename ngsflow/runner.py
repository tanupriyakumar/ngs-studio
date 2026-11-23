"""Headless runner: builds a run's Slurm job chain from pipeline.yaml. All state lives on disk in the run folder.

    python -m ngsflow.runner start   <project.yaml>      new run folder + submit the whole chain
    python -m ngsflow.runner dry-run <project.yaml>      show the exact job scripts, submit nothing
    python -m ngsflow.runner status  <run_dir>
    python -m ngsflow.runner resume  <run_dir>           resubmit only what has not finished
    python -m ngsflow.runner cancel  <run_dir>           cancel all of this run's jobs
    python -m ngsflow.runner rerun   <run_dir>           new run with the parameters saved in that run's run.json

Submitting is light (it writes small files and calls sbatch); every step itself runs as a Slurm job.
Raw data is never modified: each run writes only inside its own new run folder.
"""
import json
import os
import shutil
import sys
import time

import yaml

from . import config, manifest, samples, slurm

STATE = "run_state.json"


# ---------------------------------------------------------------- run folder
def _python():
    env = os.path.join(manifest.REPO, "env", "bin", "python")
    return env if os.path.exists(env) else sys.executable


def create_run(project_yaml, run_id=None, runs_dir=None, tools=None):
    """Freeze the project's settings into a new run folder and return its path."""
    project_yaml = os.path.abspath(project_yaml)
    cfg = config.load(project_yaml)                       # validates, makes paths absolute
    raw = yaml.safe_load(open(project_yaml))
    run_id = run_id or time.strftime("run_%Y%m%d_%H%M%S")
    run_dir = os.path.join(runs_dir or os.path.join(os.path.dirname(project_yaml), "runs"), run_id)
    os.makedirs(run_dir, mode=0o700)                      # owner-only; fails if it already exists
    raw["fastq_dir"] = cfg["fastq_dir"]
    # the jobs read THIS frozen file, so it must carry the tool paths (manifest defaults, project overrides)
    raw["tools"] = dict(tools or {}, **(raw.get("tools") or {}))
    raw["tools"].setdefault("python", _python())
    for lib in (raw.get("count") or {}).get("libraries") or []:
        lib["path"] = os.path.abspath(os.path.expanduser(lib["path"]))
    if cfg.get("samples_csv"):
        shutil.copy(cfg["samples_csv"], os.path.join(run_dir, "samples.csv"))
        raw["samples_csv"] = os.path.join(run_dir, "samples.csv")
    with open(os.path.join(run_dir, "project.yaml"), "w") as fh:
        yaml.safe_dump(raw, fh, sort_keys=False)
    return run_dir


def _cfg(run_dir, m):
    cfg = config.load(os.path.join(run_dir, "project.yaml"))
    cfg["tools"] = dict(m.get("tools") or {}, **(cfg.get("tools") or {}))
    return cfg


def _load_state(run_dir):
    p = os.path.join(run_dir, STATE)
    return json.load(open(p)) if os.path.exists(p) else None


def _save_state(run_dir, state):
    tmp = os.path.join(run_dir, STATE + ".tmp")
    json.dump(state, open(tmp, "w"), indent=1)
    os.replace(tmp, os.path.join(run_dir, STATE))


# ---------------------------------------------------------------- done markers
def _done_dir(cfg):
    d = os.path.join(cfg["workdir"], ".done")
    os.makedirs(d, exist_ok=True)
    return d


def _missing(cfg, step, n_tasks):
    """Array indexes (per-sample step) or [0] (single step) that have NOT finished successfully."""
    d = _done_dir(cfg)
    if step.get("per_sample"):
        return [i for i in range(1, n_tasks + 1) if not os.path.exists(os.path.join(d, "%s.%d" % (step["name"], i)))]
    return [] if os.path.exists(os.path.join(d, step["name"])) else [0]


def _ranges(idx):
    """[1,2,3,7] -> '1-3,7' (Slurm array syntax)."""
    out, start, prev = [], None, None
    for i in idx:
        if start is None:
            start = prev = i
        elif i == prev + 1:
            prev = i
        else:
            out.append("%d-%d" % (start, prev) if prev > start else str(start))
            start = prev = i
    if start is not None:
        out.append("%d-%d" % (start, prev) if prev > start else str(start))
    return ",".join(out)


# ---------------------------------------------------------------- submit
def _submit_chain(run_dir, m, state, dry_run=False):
    cfg = _cfg(run_dir, m)
    n = state["n_samples"]
    done_dir = _done_dir(cfg)
    last, submitted = [], []
    for step in _chain(m, state):
        todo = _missing(cfg, step, n)
        if not todo:
            continue                                        # finished earlier: never repeated
        res = dict(step["slurm"])
        res.pop("scale", None)
        res.update(cfg["slurm"].get(step["name"]) or {})    # a project may override resources
        cfg["slurm"][step["name"]] = res
        # The command is wrapped as `{ cmd; } || exit 1` so that ANY failure stops the script before the done marker
        # is written. Without it, `set -e` ignores a failure in the first part of an `A && B` command.
        cmd = step["command"].format(python=cfg["tools"].get("python") or _python(), project_yaml=cfg["_path"],
                                     array_index="${SLURM_ARRAY_TASK_ID}", run_dir=run_dir, spec_json="")
        if step.get("per_sample"):
            array = "%s%%%d" % (_ranges(todo), int(m.get("max_parallel", 20)))
            body = "{ %s\n} || exit 1\ntouch %s/%s.${SLURM_ARRAY_TASK_ID}" % (cmd, done_dir, step["name"])
        else:
            array = None
            body = "{ %s\n} || exit 1\ntouch %s/%s" % (cmd, done_dir, step["name"])
        script = slurm.write_script(cfg, step["name"], body, array=array)
        jid = slurm.submit(script, depend=last, dry_run=dry_run)
        submitted.append({"step": step["name"], "job_id": jid, "tasks": todo if step.get("per_sample") else None, "script": script})
        last = [jid]
    if not dry_run and submitted:
        state["submissions"].append({"time": time.strftime("%Y-%m-%d %H:%M:%S"), "jobs": submitted})
        state["cancelled"] = False
        _save_state(run_dir, state)
    return submitted


def _chain(m, state):
    only = state.get("only")
    return [s for s in manifest.chain(m) if not only or s["name"] in only]


def start(project_yaml, manifest_path=None, run_id=None, runs_dir=None, dry_run=False, only=None):
    m = manifest.load(manifest_path)
    run_dir = create_run(project_yaml, run_id, runs_dir, tools=m.get("tools"))
    cfg = _cfg(run_dir, m)
    found = samples.discover(cfg)                           # light: lists files / reads the small sample table
    if not found:
        shutil.rmtree(run_dir)
        raise SystemExit("No paired FASTQ files found for this project, so there is nothing to run.")
    state = {"run_id": os.path.basename(run_dir), "created": time.strftime("%Y-%m-%d %H:%M:%S"),
             "manifest": m["_path"], "manifest_version": str(m.get("manifest_version")), "n_samples": len(found),
             "account": cfg["slurm"]["account"], "submissions": [], "cancelled": False, "only": list(only) if only else None}
    _save_state(run_dir, state)
    _write_run_json(run_dir, m, state)
    jobs = _submit_chain(run_dir, m, state, dry_run=dry_run)
    return run_dir, jobs


def _write_run_json(run_dir, m, state):
    """run.json: inputs, parameters, code and environment versions (PRD X1). The reports step adds checksums and job ids."""
    import hashlib
    import subprocess
    try:
        commit = subprocess.run(["git", "-C", manifest.REPO, "rev-parse", "HEAD"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                                universal_newlines=True, timeout=20).stdout.strip() or "no commit yet (uncommitted working copy)"
    except Exception:
        commit = "unknown"
    lock = os.path.join(manifest.REPO, "install", "env.lock.txt")
    rec = {"run_id": state["run_id"], "created": state["created"], "manifest": m["_path"], "manifest_version": str(m.get("manifest_version")),
           "pipeline_commit": commit,
           "environment_lock": {"file": lock, "sha256": hashlib.sha256(open(lock, "rb").read()).hexdigest()} if os.path.exists(lock) else None,
           "steps": state.get("only") or [s["name"] for s in manifest.chain(m)],
           "parameters": yaml.safe_load(open(os.path.join(run_dir, "project.yaml")))}
    json.dump(rec, open(os.path.join(run_dir, "run.json"), "w"), indent=1)


def rerun(run_dir, run_id=None):
    """Start a new run with exactly the parameters recorded in an earlier run's run.json (PRD X2)."""
    rec = json.load(open(os.path.join(run_dir, "run.json")))
    parent = os.path.dirname(os.path.abspath(run_dir))
    tmp = os.path.join(parent, ".rerun_%d.yaml" % os.getpid())
    params = dict(rec["parameters"])
    if params.get("samples_csv"):                      # the frozen sample table lives inside the old run folder
        params["samples_csv"] = os.path.join(os.path.abspath(run_dir), "samples.csv")
    with open(tmp, "w") as fh:
        yaml.safe_dump(params, fh, sort_keys=False)
    try:
        return start(tmp, manifest_path=rec.get("manifest"), run_id=run_id or time.strftime("rerun_%Y%m%d_%H%M%S"), runs_dir=parent)
    finally:
        os.remove(tmp)


def resume(run_dir):
    """Resubmit only the steps (and, for per-sample steps, only the samples) that have not finished."""
    state = _load_state(run_dir)
    if state is None:
        raise SystemExit("%s is not a run folder." % run_dir)
    active = [j for j, st in slurm.status(_job_ids(state)).items() if set(st) & {"PENDING", "RUNNING", "CONFIGURING", "COMPLETING"}]
    if active:
        raise SystemExit("This run still has jobs in the queue (%s). Wait for them, or cancel the run first." % ", ".join(active))
    return _submit_chain(run_dir, manifest.load(state["manifest"]), state)


def _job_ids(state):
    return [j["job_id"] for sub in state["submissions"] for j in sub["jobs"]]


def cancel(run_dir):
    state = _load_state(run_dir)
    ids = _job_ids(state)
    slurm.cancel(ids)
    state["cancelled"] = True
    _save_state(run_dir, state)
    return ids


# ---------------------------------------------------------------- status
def status(run_dir):
    """Per step: 'done', 'running', 'queued', 'failed', 'cancelled' or 'not started' (from markers + one batched query)."""
    state = _load_state(run_dir)
    m = manifest.load(state["manifest"])
    cfg = _cfg(run_dir, m)
    latest = {}
    for sub in state["submissions"]:
        for j in sub["jobs"]:
            latest[j["step"]] = j["job_id"]
    live = slurm.status(list(latest.values()))
    out, blocked = [], False
    for step in _chain(m, state):
        n = state["n_samples"] if step.get("per_sample") else 1
        missing = _missing(cfg, step, state["n_samples"])
        jid = latest.get(step["name"])
        states = set(live.get(jid, [])) if jid else set()
        if not missing:
            s = "done"
        elif states & {"RUNNING", "COMPLETING", "CONFIGURING"}:
            s = "running"
        elif states & {"PENDING"}:
            s = "queued"
        elif state.get("cancelled"):
            s = "cancelled"
        elif jid and not blocked:
            s = "failed"
        else:
            s = "not started" if not blocked else "waiting for an earlier step"
        if s in ("failed", "cancelled"):
            blocked = True
        out.append({"step": step["name"], "label": step.get("label", step["name"]), "state": s, "job_id": jid,
                    "done": n - len(missing), "total": n, "slurm_states": sorted(states)})
    overall = ("done" if all(x["state"] == "done" for x in out) else
               "failed" if any(x["state"] == "failed" for x in out) else
               "cancelled" if any(x["state"] == "cancelled" for x in out) else "running")
    return {"run_id": state["run_id"], "state": overall, "steps": out}


def main(argv=None):
    a = argv or sys.argv[1:]
    if len(a) < 2:
        raise SystemExit(__doc__)
    cmd, target = a[0], a[1]
    mpath = a[a.index("--manifest") + 1] if "--manifest" in a else None
    if cmd in ("start", "dry-run"):
        run_dir, jobs = start(target, mpath, dry_run=(cmd == "dry-run"))
        if cmd == "dry-run":
            for j in jobs:
                print("\n=====", j["step"], "=====\n" + open(j["script"]).read())
            shutil.rmtree(run_dir)
        else:
            print("run folder:", run_dir)
    elif cmd == "status":
        st = status(target)
        print("%s: %s" % (st["run_id"], st["state"]))
        for s in st["steps"]:
            print("  %-10s %-12s %d/%d  %s" % (s["step"], s["state"], s["done"], s["total"], s["job_id"] or ""))
    elif cmd == "resume":
        jobs = resume(target)
        print("resubmitted:", ", ".join("%s (%s)" % (j["step"], j["job_id"]) for j in jobs) or "nothing: everything has finished")
    elif cmd == "cancel":
        print("cancelled jobs:", ", ".join(cancel(target)))
    elif cmd == "rerun":
        print("run folder:", rerun(target)[0])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
