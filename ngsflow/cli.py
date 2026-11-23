"""ngsflow command line."""
import argparse
import glob
import os
import sys

from . import checks, config, construct, samples, slurm


def cmd_init(a):
    p = os.path.join(a.dir, "project.yaml")
    os.makedirs(a.dir, exist_ok=True)
    if os.path.exists(p) and not a.force:
        sys.exit("%s exists (use --force)" % p)
    open(p, "w").write(config.TEMPLATE)
    print("wrote", p, "- fill in slurm.account, adapters and libraries, then: ngsflow run", p)


def cmd_run(a):
    cfg = config.load(a.config)
    stages = a.stages.split(",") if a.stages else ["bcl_convert", "check", "merge", "count", "summary"]
    if a.skip_check and "check" in stages:
        stages.remove("check")
    if cfg.get("bcl_convert") and "bcl_convert" in stages:
        missing = [] if construct.flanks_ok(cfg) else ["all samples"]
    else:
        try:
            missing = construct.missing_flanks(cfg, samples.discover(cfg))
        except KeyError as e:
            sys.exit("config error: %s" % e)
    flanks_known = not missing
    if not flanks_known and any(x in stages for x in ("merge", "count", "summary")):
        stages = [x for x in stages if x in ("bcl_convert", "check")] or ["check"]
        if "check" not in stages:
            stages.append("check")
        print("These samples have no usable flanks yet (paired mode needs both): %s\nSo I will only CHECK the reads.\n"
              % (", ".join(missing[:6]) + (" ..." if len(missing) > 6 else "")) +
              "The check suggests the flanking sequences it sees: add them as an adapter set (nb.add_adapters) and run again.")
    dry = a.dry_run
    if not checks.report(checks.preflight(cfg, stages)):
        sys.exit("\nFix the errors above, then run again. Nothing was submitted.")
    last = []
    os.makedirs(cfg["workdir"], exist_ok=True)

    if "bcl_convert" in stages and cfg.get("bcl_convert"):
        b = cfg["bcl_convert"]
        outdir = cfg["fastq_dir"]
        body = " ".join([
            (cfg.get("tools") or {}).get("bcl_convert", "bcl-convert"),
            "--bcl-input-directory", b["run_dir"], "--output-directory", outdir,
            "--sample-sheet", b["sample_sheet"],
            "--bcl-num-conversion-threads", "${SLURM_CPUS_PER_TASK}",
            "--bcl-num-compression-threads", "${SLURM_CPUS_PER_TASK}",
            "--force"] + [str(x) for x in b.get("extra_args") or []])
        last = [slurm.submit(slurm.write_script(cfg, "bcl_convert", body), dry_run=dry)]

    queued_bcl = "bcl_convert" in stages and cfg.get("bcl_convert")
    if queued_bcl:
        # FASTQs don't exist yet: size the arrays from the SampleSheet and let a `prepare`
        # job write the real sample list once bcl-convert has finished.
        from . import wizard
        n = len(wizard.sheet_samples(cfg["bcl_convert"]["sample_sheet"]))
        if n == 0:
            sys.exit("No samples found in %s" % cfg["bcl_convert"]["sample_sheet"])
        last = [slurm.submit(slurm.write_script(cfg, "prepare", slurm.worker(cfg, "prepare")), depend=last, dry_run=dry)]
        print("%d samples in the SampleSheet" % n)
    else:
        found = samples.discover(cfg)
        if not found:
            sys.exit("no FASTQs found in %s (lane=%s)" % (cfg["fastq_dir"], cfg.get("lane")))
        samples.write_manifest(cfg, found)
        n = len(found)
        print("%d samples:" % n, ", ".join(s["id"] for s in found[:8]), "..." if n > 8 else "")
    arr = "1-%d" % max(n, 1)

    if "check" in stages:
        last = [slurm.submit(slurm.write_script(cfg, "check", slurm.worker(cfg, "check")), depend=last, dry_run=dry)]
    if "merge" in stages:
        last = [slurm.submit(slurm.write_script(cfg, "merge", slurm.worker(cfg, "merge", "${SLURM_ARRAY_TASK_ID}"), array=arr),
                             depend=last, dry_run=dry)]
    if "count" in stages:
        last = [slurm.submit(slurm.write_script(cfg, "count", slurm.worker(cfg, "count", "${SLURM_ARRAY_TASK_ID}"), array=arr),
                             depend=last, dry_run=dry)]
    if "summary" in stages:
        slurm.submit(slurm.write_script(cfg, "summary", slurm.worker(cfg, "summary")), depend=last, dry_run=dry)
    if slurm.SUBMITTED and not dry:
        import json, time
        jf = os.path.join(cfg["workdir"], "jobs.json")
        hist = json.load(open(jf)) if os.path.exists(jf) else []
        hist.append({"time": time.strftime("%Y-%m-%d %H:%M:%S"), "jobs": [{"stage": st, "id": j} for st, j in slurm.SUBMITTED]})
        json.dump(hist, open(jf, "w"), indent=1)
    print("outputs ->", cfg["workdir"])


def cmd_new(a):
    from . import wizard
    wizard.main(a)


def cmd_report(a):
    from . import report
    cfg = config.load(a.config)
    print("wrote", report.build(cfg["workdir"], cfg))


def cmd_enrich(a):
    import json, re
    cfg = config.load(a.config)
    sel = [x for x in a.selected.split(",") if x and x != a.input]
    if not sel:
        sys.exit("choose at least one selected sample")
    d = os.path.join(cfg["workdir"], "enrichment")
    os.makedirs(d, exist_ok=True)
    tag = re.sub(r"\W+", "_", "vs_%s_%d" % (a.input, len(sel)))
    spec = os.path.join(d, tag + ".json")
    for ext in (".csv", "_top100.csv", ".png"):
        if os.path.exists(os.path.join(d, tag + ext)):
            os.remove(os.path.join(d, tag + ext))
    json.dump({"input": a.input, "selected": sel, "min_input": a.min_input, "tag": tag}, open(spec, "w"))
    cfg["slurm"].setdefault("enrich", {"cpus": 1, "mem": "16G", "time": "0:30:00"})
    jid = slurm.submit(slurm.write_script(cfg, "enrich", slurm.worker(cfg, "enrich", spec), tag="enrich_" + tag))
    json.dump({"job": jid, "tag": tag}, open(os.path.join(d, "latest.json"), "w"))
    print("enrichment job", jid, "tag", tag)


def cmd_status(a):
    cfg = config.load(a.config)
    qc = os.path.join(cfg["workdir"], "qc")
    rows = samples.read_manifest(cfg["workdir"])
    for s in rows:
        m = os.path.exists(os.path.join(qc, s["id"] + ".merge.json"))
        c = os.path.exists(os.path.join(qc, s["id"] + ".count.json"))
        print("%-40s merge=%s count=%s" % (s["id"], "done" if m else "-", "done" if c else "-"))
    print("summary:", "done" if os.path.exists(os.path.join(cfg["workdir"], "qc_summary.tsv")) else "-")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="ngsflow")
    sp = ap.add_subparsers(dest="cmd", required=True)
    i = sp.add_parser("init"); i.add_argument("dir", nargs="?", default="."); i.add_argument("--force", action="store_true"); i.set_defaults(f=cmd_init)
    r = sp.add_parser("run"); r.add_argument("config"); r.add_argument("--stages", help="comma list: bcl_convert,check,merge,count,summary")
    r.add_argument("--dry-run", action="store_true"); r.add_argument("--skip-check", action="store_true", help="do not run the read sanity check first"); r.set_defaults(f=cmd_run)
    n = sp.add_parser("new", aliases=["wizard"], help="guided setup"); n.add_argument("dir", nargs="?", default="."); n.set_defaults(f=cmd_new)
    rp = sp.add_parser("report"); rp.add_argument("config"); rp.set_defaults(f=cmd_report)
    en = sp.add_parser("enrich", help="submit an enrichment job (selected samples vs an input sample)")
    en.add_argument("config"); en.add_argument("--input", required=True); en.add_argument("--selected", required=True)
    en.add_argument("--min-input", type=int, default=5); en.set_defaults(f=cmd_enrich)
    s = sp.add_parser("status"); s.add_argument("config"); s.set_defaults(f=cmd_status)
    a = ap.parse_args(argv)
    try:
        a.f(a)
    except config.ConfigError as e:
        sys.exit("config error: " + str(e))


if __name__ == "__main__":
    main()
