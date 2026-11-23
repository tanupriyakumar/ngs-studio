"""Generate sbatch scripts and submit them with dependencies."""
import os
import subprocess
import sys


def _res(cfg, stage):
    s = cfg["slurm"]
    defaults = {"prepare": {"cpus": 1, "mem": "4G", "time": "0:20:00"}, "check": {"cpus": 4, "mem": "16G", "time": "1:00:00"}}
    r = dict(s.get(stage) or defaults.get(stage, {}))
    r.setdefault("partition", s.get("partition", "normal"))
    return r


def write_script(cfg, stage, body, array=None, tag=None):
    s = cfg["slurm"]
    r = _res(cfg, stage)
    logdir = os.path.join(cfg["workdir"], "logs")
    os.makedirs(logdir, exist_ok=True)
    jobdir = os.path.join(cfg["workdir"], "jobs")
    os.makedirs(jobdir, exist_ok=True)
    name = "%s_%s" % (cfg.get("project", "ngsflow"), stage)
    ident = "%A_%a" if array else "%j"
    lines = [
        "#!/bin/bash",
        "#SBATCH --account=%s" % s["account"],
        "#SBATCH --partition=%s" % r["partition"],
        "#SBATCH --nodes=1",
        "#SBATCH --ntasks-per-node=1",
        "#SBATCH --cpus-per-task=%s" % r.get("cpus", 1),
        "#SBATCH --mem=%s" % r.get("mem", "8G"),
        "#SBATCH --time=%s" % r.get("time", "1:00:00"),
        "#SBATCH --job-name=%s" % name,
        "#SBATCH --output=%s/%s_%s.out" % (logdir, stage, ident),
        "#SBATCH --error=%s/%s_%s.err" % (logdir, stage, ident),
    ]
    if array:
        lines.append("#SBATCH --array=%s" % array)
    lines += ["", "set -euo pipefail", ""]
    lines += list((cfg.get("tools") or {}).get("env_setup") or [])
    lines += ["export PYTHONPATH=%s:${PYTHONPATH:-}" % os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ""]
    lines.append(body)
    path = os.path.join(jobdir, "%s.sbatch" % (tag or stage))
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


SUBMITTED = []   # (stage, job id) for this process, written to jobs.json by the CLI


def submit(path, depend=None, dry_run=False):
    cmd = ["sbatch", "--parsable"]
    if depend:
        cmd.append("--dependency=afterok:%s" % ",".join(depend))
        cmd.append("--kill-on-invalid-dep=yes")      # if an earlier step fails, later ones leave the queue
    cmd.append(path)
    if dry_run:
        print("[dry-run]", " ".join(cmd))
        return "DRYRUN"
    out = subprocess.run(cmd, check=True, stdout=subprocess.PIPE, text=True).stdout.strip()
    jid = out.split(";")[0]
    print("submitted %s -> %s" % (os.path.basename(path), jid))
    SUBMITTED.append((os.path.basename(path)[:-len(".sbatch")], jid))
    return jid


def worker(cfg, *args):
    py = (cfg.get("tools") or {}).get("python") or sys.executable
    return "%s -m ngsflow.worker %s %s" % (py, cfg["_path"], " ".join(str(a) for a in args))


# ---------------------------------------------------------------- accounts, partitions, status, cancel
ACCOUNT_RE = r"^[pb]\d+$"          # General Access (p...) and Priority Access (b...) allocations
GENERAL = [("short", 4), ("normal", 48), ("long", 168)]     # partition, max hours (General Access accounts)


def _out(cmd, timeout=30):
    return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, timeout=timeout).stdout


def accounts():
    """The user's Slurm allocations, read from their unix groups (never hard-coded).
    a9009 and classroom allocations (e...) are not offered."""
    import re
    return sorted(g for g in _out(["groups"]).split() if re.match(ACCOUNT_RE, g))


def _hours(limit):
    """'4:00:00' / '2-00:00:00' / 'infinite' -> hours (float)."""
    if not limit or limit == "infinite":
        return float("inf")
    days, _, rest = limit.rpartition("-")
    parts = [int(x) for x in rest.split(":")]
    while len(parts) < 3:
        parts = [0] + parts
    return (int(days) if days else 0) * 24 + parts[0] + parts[1] / 60.0 + parts[2] / 3600.0


def partitions(account):
    """Partitions this account may use, with their time limits read live from sinfo: [(partition, max_hours)].

    Quest does not publish account/partition pairs through sinfo, so the pairing rule is the documented one:
    General Access accounts (p...) use short / normal / long; Priority Access accounts (b...) use the partition
    named after the account. An account with no usable partition returns [] and is not selectable."""
    limits = {}
    for line in _out(["sinfo", "-h", "-o", "%R|%l"]).splitlines():
        name, _, limit = line.partition("|")
        limits.setdefault(name.strip(), _hours(limit.strip()))
    if account.startswith("p"):
        return [(n, limits[n]) for n, _ in GENERAL if n in limits]
    return [(account, limits[account])] if account in limits else []


def suggest_partition(account, hours):
    """The shortest queue that fits the requested time (short queues start soonest), or None."""
    for name, limit in partitions(account):
        if hours <= limit:
            return name
    return None


def status(job_ids):
    """One batched squeue call, then one sacct call for jobs that have left the queue: {job_id: state}."""
    job_ids = [str(j) for j in job_ids]
    if not job_ids:
        return {}
    st = {}
    for line in _out(["squeue", "-h", "-j", ",".join(job_ids), "-o", "%i|%T"]).splitlines():
        jid, state = line.split("|")
        st.setdefault(jid.split("_")[0], set()).add(state)
    gone = [j for j in job_ids if j not in st]
    if gone:
        for line in _out(["sacct", "-X", "-n", "-P", "-j", ",".join(gone), "-o", "JobID,State"]).splitlines():
            jid, state = line.split("|")[:2]
            st.setdefault(jid.split("_")[0], set()).add(state.split()[0])
    return {j: sorted(s) for j, s in st.items()}


def cancel(job_ids):
    job_ids = [str(j) for j in job_ids]
    if job_ids:
        subprocess.run(["scancel"] + job_ids, check=False)
