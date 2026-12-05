"""Phase 2 acceptance test. Runs INSIDE a Slurm job (submitted by bin/run-e2e).

  1. Build a small test dataset: the first 20,000 read pairs of three GMCF3812QC samples.
  2. Reference: run the pipeline stages by hand, one after another, in this job.
  3. Runner: launch the same project through the manifest-driven runner (separate Slurm jobs) and compare outputs.
  4. Resume: a run whose count step fails for one sample must resume without redoing finished work, and then match too.
"""
import gzip
import hashlib
import os
import shutil
import subprocess
import sys
import time

import yaml

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from ngsflow import manifest, runner          # noqa: E402

ACCOUNT = sys.argv[1]
WORK = os.path.join(REPO, "tests", "e2e_work")
SRC = os.environ.get("NGS_STUDIO_TEST_FASTQ") or sys.exit("Set NGS_STUDIO_TEST_FASTQ to a folder holding the test samples' .fastq.gz files.")
SAMPLES = ["3812-001-A1_S1_L001", "3812-016-BInput_S16_L001", "3812-025-E9_S25_L001"]
LIB = os.environ.get("NGS_STUDIO_TEST_LIB", "/projects/p30802/Tanu/SpyCatcher_Lib2_DNAworks")
PY = os.path.join(REPO, "env", "bin", "python")
COMPARE = ["count_matrix.csv", "qc_summary.tsv", "variant_ids.csv"] + ["counts/%s.csv" % s for s in SAMPLES]
failures = []


def say(*a):
    print(*a, flush=True)


def check(ok, what):
    say(("PASS  " if ok else "FAIL  ") + what)
    if not ok:
        failures.append(what)


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest() if os.path.exists(path) else "missing"


def make_data():
    d = os.path.join(WORK, "fastq")
    os.makedirs(d)
    for s in SAMPLES:
        for r in ("R1", "R2"):
            name = "%s_%s_001.fastq.gz" % (s, r)
            with gzip.open(os.path.join(SRC, name), "rt") as fi, gzip.open(os.path.join(d, name), "wt") as fo:
                for i, line in enumerate(fi):
                    if i >= 80000:
                        break
                    fo.write(line)
    return d


def write_project(folder, fastq):
    os.makedirs(folder)
    cfg = {"project": "e2e", "slurm": {"account": ACCOUNT, "partition": "short"}, "fastq_dir": fastq, "lane": None,
           "construct": {"five_prime_flank": "TCGGCTTCGCATACG", "three_prime_flank": "CACGAGGGTGGAGGT", "either_orientation": True,
                         "error_rate": 0.1, "discard_untrimmed": True},
           "merge": {"mode": "pear", "keep_intermediate": False},
           "count": {"libraries": [{"path": LIB + "/SpyCatcher_Lib2_combined_random_split1.csv", "seq_col": 1, "id_col": 0},
                                   {"path": LIB + "/SpyCatcher_Lib2_combined_random_split2_with_standard.csv", "seq_col": 1, "id_col": 0}]},
           "tools": dict(manifest.load()["tools"])}
    p = os.path.join(folder, "project.yaml")
    yaml.safe_dump(cfg, open(p, "w"), sort_keys=False)
    return p


def by_hand(project):
    """The existing code run directly, stage by stage (what a person would do without the runner)."""
    env = dict(os.environ, PYTHONPATH=REPO, SLURM_CPUS_PER_TASK=os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    for stage in [["prepare"], ["check"]] + [["merge", str(i)] for i in (1, 2, 3)] + [["count", str(i)] for i in (1, 2, 3)] + [["summary"]]:
        subprocess.run([PY, "-m", "ngsflow.worker", project] + stage, check=True, env=env, stdout=subprocess.DEVNULL)


def wait(run_dir, until, minutes=50):
    t0 = time.time()
    while time.time() - t0 < minutes * 60:
        st = runner.status(run_dir)
        active = any(s["state"] in ("running", "queued") for s in st["steps"])
        if st["state"] in until and not active:
            return st
        time.sleep(30)                         # the scheduler is asked at most twice a minute
    raise SystemExit("timed out waiting for %s" % run_dir)


def same_as_reference(run_dir, ref_out, label):
    out = os.path.join(run_dir, "ngsflow_out")
    diff = [f for f in COMPARE if sha(os.path.join(out, f)) != sha(os.path.join(ref_out, f))]
    check(not diff, "%s: outputs are byte-identical to the by-hand run (%d files)%s" % (label, len(COMPARE), "" if not diff else " DIFFERENT: " + ", ".join(diff)))


def main():
    shutil.rmtree(WORK, ignore_errors=True)
    os.makedirs(WORK)
    fastq = make_data()
    say("test data:", fastq)

    ref = write_project(os.path.join(WORK, "reference"), fastq)
    by_hand(ref)
    ref_out = os.path.join(WORK, "reference", "ngsflow_out")
    check(all(os.path.exists(os.path.join(ref_out, f)) for f in COMPARE), "by-hand reference run produced every output")
    n_var = sum(1 for _ in open(os.path.join(ref_out, "count_matrix.csv"))) - 1
    check(n_var > 1000, "reference has a meaningful number of counted variants (%d)" % n_var)

    # --- 3. the runner
    proj = write_project(os.path.join(WORK, "project"), fastq)
    before = {f: sha(os.path.join(fastq, f)) for f in os.listdir(fastq)}
    run_dir, jobs = runner.start(proj, run_id="equivalence")
    check(len(jobs) == 6, "runner submitted 6 chained jobs from a compute node: " + ", ".join(j["job_id"] for j in jobs))
    st = wait(run_dir, ("done", "failed"))
    check(st["state"] == "done", "runner run finished: " + ", ".join("%s=%s" % (s["step"], s["state"]) for s in st["steps"]))
    same_as_reference(run_dir, ref_out, "runner")
    check(before == {f: sha(os.path.join(fastq, f)) for f in os.listdir(fastq)}, "raw data untouched (same files, same checksums)")

    # --- 4. a deliberately failed step, then resume
    m = yaml.safe_load(open(os.path.join(REPO, "pipeline.yaml")))
    for s in m["steps"]:
        if s["name"] == "count":     # sample 2 fails until the file 'allow' exists in the run folder
            s["command"] = 'bash -c "[ {array_index} != 2 ] || [ -f {run_dir}/allow ]" && ' + s["command"]
    bad = os.path.join(WORK, "pipeline_failing.yaml")
    yaml.safe_dump(m, open(bad, "w"), sort_keys=False)
    run2, _ = runner.start(proj, manifest_path=bad, run_id="resume")
    st = wait(run2, ("failed",))
    states = {s["step"]: s for s in st["steps"]}
    check(states["count"]["state"] == "failed" and states["count"]["done"] == 2, "count failed for exactly one sample (2 of 3 done)")
    check(states["merge"]["state"] == "done" and states["summary"]["state"] != "done", "earlier steps done, later step did not run")
    done = os.path.join(run2, "ngsflow_out", ".done")
    stamp = {f: os.path.getmtime(os.path.join(done, f)) for f in os.listdir(done)}
    counts_before = {i: os.path.getmtime(os.path.join(run2, "ngsflow_out", "counts", SAMPLES[i] + ".csv")) for i in (0, 2)}
    open(os.path.join(run2, "allow"), "w").close()
    again = runner.resume(run2)
    check([(j["step"], j["tasks"]) for j in again] == [("count", [2]), ("summary", None), ("reports", None)],
          "resume resubmitted only the failed sample and the step after it: %s" % [(j["step"], j["tasks"]) for j in again])
    st = wait(run2, ("done", "failed"))
    check(st["state"] == "done", "resumed run finished")
    check(all(os.path.getmtime(os.path.join(done, f)) == t for f, t in stamp.items()), "finished steps were not repeated (their markers are unchanged)")
    check(all(os.path.getmtime(os.path.join(run2, "ngsflow_out", "counts", SAMPLES[i] + ".csv")) == t for i, t in counts_before.items()),
          "counts of the samples that had finished were not rewritten")
    same_as_reference(run2, ref_out, "resumed run")

    say("\n%s" % ("ALL PASSED" if not failures else "%d FAILED" % len(failures)))
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
