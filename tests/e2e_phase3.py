"""Phase 3 acceptance test. Runs INSIDE a Slurm job (bin/run-e2e3). Drives a whole analysis through the same
web API the wizard page uses: project -> files -> library (two files) -> adapters -> read check -> run -> report."""
import hashlib
import os
import shutil
import sys
import time

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
WORK = os.path.join(REPO, "tests", "e2e_work3")
shutil.rmtree(WORK, ignore_errors=True)
os.makedirs(WORK)
os.environ["CDNA_STUDIO_BASE"] = os.path.join(WORK, "projects")

from fastapi.testclient import TestClient      # noqa: E402
from studio import wizard as wz                 # noqa: E402
from studio.server import COOKIE, create_app    # noqa: E402

wz.HOME = os.path.join(WORK, "home")           # keep the test out of the real project list
ACCOUNT = sys.argv[1]
FASTQ = os.path.join(REPO, "tests", "e2e_work", "fastq")
REF = os.path.join(REPO, "tests", "e2e_work", "reference", "ngsflow_out")
LIB = os.environ.get("NGS_STUDIO_TEST_LIB", "/projects/p30802/Tanu/SpyCatcher_Lib2_DNAworks")
failures = []


def check(ok, what):
    print(("PASS  " if ok else "FAIL  ") + what, flush=True)
    if not ok:
        failures.append(what)


c = TestClient(create_app("tok", account=ACCOUNT))
c.cookies.set(COOKIE, "tok")


def do(action, **body):
    r = c.post("/api/do/" + action, json=body, headers={"x-ngs-studio": "1"})
    j = r.json()
    if not j.get("ok"):
        raise SystemExit("API %s failed: %s %s" % (action, j.get("error"), j.get("detail", "")))
    return j


def wait(action, d, until, minutes=40):
    t0 = time.time()
    while time.time() - t0 < minutes * 60:
        r = do(action, dir=d)["result"]
        if r["state"] in until:
            return r
        time.sleep(30)
    raise SystemExit("timed out waiting for " + action)


check(c.get("/").status_code == 200 and "app.js" in c.get("/").text, "the wizard page is served")
check(c.get("/static/app.js").status_code == 200, "its script is served from the tool itself (no outside files)")
home = do("projects")["result"]
check(ACCOUNT in home["accounts"], "the allocation list comes from the user's own groups")
p = do("create", name="E2E wizard", account=ACCOUNT)["result"]
d = p["dir"]
check(d.startswith(os.environ["CDNA_STUDIO_BASE"]), "project saved under the chosen projects folder")
check(do("browse", path=FASTQ)["result"]["pairs"] == 3, "file browser finds the 3 read pairs")
r = do("add_files", dir=d, folder=FASTQ)
check(r["result"]["added"] == 3 and len(r["project"]["samples"]) == 3, "3 samples added")
look = do("library_look", path=LIB + "/SpyCatcher_Lib2_combined_random_split1.csv")["result"]
check(look["seq_col"] == 1 and look["id_col"] == 0, "library columns detected (DNA in column 2, names in column 1)")
proj = do("library_add", dir=d, path=look["path"], seq_col=1, id_col=0, name="Lib2")["project"]
lib_id = proj["libraries"][0]["id"]
proj = do("library_add", dir=d, path=LIB + "/SpyCatcher_Lib2_combined_random_split2_with_standard.csv", seq_col=1, id_col=0, library_id=lib_id)["project"]
check(len(proj["libraries"]) == 1 and len(proj["libraries"][0]["files"]) == 2, "one library made of two files")
check(all(s["library"] == lib_id for s in proj["samples"]), "every sample uses that one library")
det = do("library_detect", dir=d, library_id=lib_id)["result"]
check(det["found"] and det["start"] == "GGGTCGGCTTCGCATACG" and det["end"] == "CACGAGGGTGGAGGTTCC", "library adapters detected across both files: %s ... %s" % (det["start"], det["end"]))
std = next(x for x in do("presets")["result"] if x["label"] == "Standard adapter set")
do("settings", dir=d, adapters={"five": std["five"], "three": std["three"], "mode": std["mode"], "either": std["either"]},
   advanced={"error_rate": 0.1, "cut_discard": True})      # the by-hand reference run used 0.1
names = {s["id"]: n for s, n in zip(proj["samples"], ["A1_test", "BInput_test", "E9_test"])}
do("set_samples", dir=d, samples=[{"id": k, "name": v, "group": "QC"} for k, v in names.items()])

do("check_start", dir=d)
chk = wait("check_status", d, ("done", "failed"))
check(chk["state"] == "done" and chk.get("verdict") == "pass", "read check passed: " + ", ".join(
    "%s merge %s%% adapters %s%% library %s%%" % (s["name"], s.get("merge_pct"), s.get("flank_found_pct"), s.get("library_pct")) for s in chk.get("samples", [])))
rev = do("review", dir=d)["result"]
check(rev["ready"] and rev["samples"] == 3, "review says ready: %s queue, about %s min" % (rev["partition"], rev["minutes"]))
check(len(do("scripts", dir=d)["result"]) == 6, "job scripts can be shown without submitting")
run = do("run_start", dir=d)["result"]
st = wait("run_status", d, ("done", "failed"))
check(st["state"] == "done", "full run finished: " + ", ".join("%s=%s" % (s["step"], s["state"]) for s in st["steps"]))
rep = c.get("/api/report", params={"dir": d, "run": run["run_dir"]})
check(rep.status_code == 200 and "A1_test" in rep.text, "QC report is served and uses the sample names typed in the wizard")
out = os.path.join(run["run_dir"], "ngsflow_out")
sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest() if os.path.exists(f) else "missing"
if os.path.isdir(REF):
    same = [f for f in sorted(os.listdir(os.path.join(REF, "counts"))) if sha(os.path.join(REF, "counts", f)) == sha(os.path.join(out, "counts", f))]
    check(len(same) == 3, "per-sample counts are byte-identical to the by-hand reference run (%d of 3)" % len(same))
else:
    print("NOTE  no Phase 2 reference on disk; skipped the comparison", flush=True)
check(os.path.exists(os.path.join(run["run_dir"], "project.yaml")), "the run folder holds its own frozen settings")
print("\n%s" % ("ALL PASSED" if not failures else "%d FAILED" % len(failures)), flush=True)
sys.exit(1 if failures else 0)
