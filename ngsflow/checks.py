"""Pre-flight checks. Every message says what is wrong AND what to do about it."""
import getpass
import os
import shutil
import subprocess

from . import construct, samples


def user_accounts():
    """Accounts this user may submit to, minus ones we never offer (a9009, classroom e*)."""
    try:
        out = subprocess.run(["sacctmgr", "-nP", "show", "assoc", "user=" + getpass.getuser(), "format=account"],
                             stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, timeout=20).stdout
    except Exception:
        return []
    accts = sorted({l.strip() for l in out.splitlines() if l.strip()})
    return [a for a in accts if a != "a9009" and not a.startswith("e")]


def _which(path):
    return os.path.isfile(path) if os.sep in path else shutil.which(path) is not None


def preflight(cfg, stages):
    """Return list of (level, message); level is 'error' or 'warn'."""
    res = []
    add = lambda lvl, msg: res.append((lvl, msg))
    acct = cfg["slurm"]["account"]
    if acct.startswith("e"):
        add("error", "Account '%s' looks like a classroom allocation. Choose a research account (run `ngsflow new` to see yours)." % acct)
    mine = user_accounts()
    if mine and acct not in mine and not acct.startswith("e"):
        add("error", "You don't appear to have access to account '%s'. Your accounts: %s." % (acct, ", ".join(mine)))

    t = cfg.get("tools") or {}
    if "bcl_convert" in stages and cfg.get("bcl_convert"):
        b = cfg["bcl_convert"]
        if not os.path.isdir(b["run_dir"]):
            add("error", "Run folder not found: %s. Check the path to the sequencer output." % b["run_dir"])
        elif not os.path.exists(os.path.join(b["run_dir"], "CopyComplete.txt")):
            add("warn", "The run folder has no CopyComplete.txt, so the sequencer may still be copying. Wait for the copy to finish.")
        if not os.path.isfile(b["sample_sheet"]):
            add("error", "SampleSheet not found: %s." % b["sample_sheet"])
        if not _which(t.get("bcl_convert", "bcl-convert")):
            add("error", "bcl-convert program not found at '%s'. Set tools.bcl_convert in project.yaml." % t.get("bcl_convert"))
    if "merge" in stages:
        for tool in ("pear", "cutadapt"):
            if not _which(t.get(tool, tool)):
                add("error", "'%s' not found (looked for '%s'). Set tools.%s in project.yaml or add a module load to tools.env_setup." % (tool, t.get(tool, tool), tool))
    if (cfg.get("merge") or {}).get("mode") == "paired" and "merge" in stages:
        if construct.cutadapt_paired_args(cfg)[0] is None:
            add("warn", "merge.mode is 'paired', which needs both construct flanks. Only the read check will run until both are filled in.")
    sets = cfg.get("adapter_sets") or {}
    if cfg.get("samples_csv"):
        if not os.path.exists(cfg["samples_csv"]):
            add("error", "samples file not found: %s" % cfg["samples_csv"])
        else:
            rows = samples.from_csv(cfg["samples_csv"])
            for r in rows:
                for k in ("r1", "r2"):
                    if not os.path.exists(r[k]):
                        add("error", "%s: file not found: %s" % (r["id"], r[k]))
            unknown = sorted({r["adapters"] for r in rows if r["adapters"] and r["adapters"] not in sets})
            if unknown:
                bad = [r["id"] for r in rows if r["adapters"] in unknown]
                add("error", "%d sample(s) point at an adapter set that was deleted (%s). Choose an adapter set for them in tab 3."
                    % (len(bad), ", ".join(bad[:5])))
            no_lib = sorted({r["adapters"] for r in rows if r["adapters"] in sets and not sets[r["adapters"]].get("libraries")})
            if no_lib:
                add("error", "adapter set without a reference library: %s. Add one (tab 3, step B)."
                    % "; ".join(construct.describe_set(sets[k]) for k in no_lib))
            unset = [r["id"] for r in rows if not r["adapters"]]
            if unset and not (cfg.get("construct") or {}).get("five_prime_flank"):
                add("warn", "%d sample(s) have no adapter set: %s. They will only be read-checked." % (len(unset), ", ".join(unset[:5])))
    from . import library as libmod
    all_libs = [("adapter set (%s)" % construct.describe_set(a), l) for n, a in sets.items() for l in a.get("libraries") or []] + \
               [("count.libraries", l) for l in (cfg.get("count") or {}).get("libraries") or []]
    for where, lib in all_libs:
        if not os.access(lib["path"], os.R_OK):
            add("error", "%s: library file can't be read: %s" % (where, lib["path"]))
            continue
        try:
            libmod.resolve(lib)
        except libmod.LibraryError as e:
            add("error", "%s: %s" % (where, e))
    if "count" in stages:
        pass
    if "merge" in stages and not (cfg.get("bcl_convert") and "bcl_convert" in stages):
        if not samples.discover(cfg):
            add("error", "No paired FASTQ files (*_R1_001.fastq.gz + *_R2_001.fastq.gz) found in %s%s. "
                         "Check fastq_dir%s." % (cfg["fastq_dir"], " for lane " + cfg["lane"] if cfg.get("lane") else "",
                                                 " and lane" if cfg.get("lane") else ""))
    return res


def report(results):
    for lvl, msg in results:
        print("%s  %s" % ("ERROR" if lvl == "error" else "warning", msg))
    return not any(l == "error" for l, _ in results)
