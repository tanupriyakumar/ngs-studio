"""Phase 4 acceptance test. Runs INSIDE a Slurm job (bin/run-e2e4). A whole analysis through the wizard's web API,
then: the reports exist and agree with each other, tables and files are served, and a rerun from run.json gives identical outputs."""
import csv
import hashlib
import json
import os
import shutil
import sys
import time

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
WORK = os.path.join(REPO, "tests", "e2e_work4")
shutil.rmtree(WORK, ignore_errors=True)
os.makedirs(WORK)
os.environ["CDNA_STUDIO_BASE"] = os.path.join(WORK, "projects")

from fastapi.testclient import TestClient      # noqa: E402
from studio import wizard as wz                 # noqa: E402
from studio.server import COOKIE, create_app    # noqa: E402

wz.HOME = os.path.join(WORK, "home")
ACCOUNT = sys.argv[1]
FASTQ = os.path.join(REPO, "tests", "e2e_work", "fastq")
LIB = os.environ.get("NGS_STUDIO_TEST_LIB", "/projects/p30802/Tanu/SpyCatcher_Lib2_DNAworks")
LIBFILES = [LIB + "/SpyCatcher_Lib2_combined_random_split1.csv", LIB + "/SpyCatcher_Lib2_combined_random_split2_with_standard.csv"]
NAMES = ["A1_test", "BInput_test", "E9_test"]
failures = []


def check(ok, what):
    print(("PASS  " if ok else "FAIL  ") + what, flush=True)
    if not ok:
        failures.append(what)


c = TestClient(create_app("tok", account=ACCOUNT))
c.cookies.set(COOKIE, "tok")


def do(action, **body):
    j = c.post("/api/do/" + action, json=body, headers={"x-ngs-studio": "1"}).json()
    if not j.get("ok"):
        raise SystemExit("API %s failed: %s %s" % (action, j.get("error"), j.get("detail", "")))
    return j


def wait(action, d, until, minutes=45, **kw):
    t0 = time.time()
    while time.time() - t0 < minutes * 60:
        r = do(action, dir=d, **kw)["result"]
        if r["state"] in until:
            return r
        time.sleep(30)
    raise SystemExit("timed out waiting for " + action)


def rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest() if os.path.exists(f) else "missing"

# ---- set up and run, exactly as a student would through the page
d = do("create", name="E2E reports", account=ACCOUNT)["result"]["dir"]
do("add_files", dir=d, folder=FASTQ)
proj = do("library_add", dir=d, path=LIBFILES[0], seq_col=1, id_col=0, name="Lib2")["project"]
lib_id = proj["libraries"][0]["id"]
proj = do("library_add", dir=d, path=LIBFILES[1], seq_col=1, id_col=0, library_id=lib_id)["project"]
do("library_detect", dir=d, library_id=lib_id)
std = next(x for x in do("presets")["result"] if x["label"] == "Standard adapter set")
do("settings", dir=d, adapters={"five": std["five"], "three": std["three"], "mode": std["mode"], "either": std["either"]})
do("set_samples", dir=d, samples=[{"id": s["id"], "name": n, "group": g} for s, n, g in zip(proj["samples"], NAMES, ["QC", "QC", "Selected"])])
do("check_start", dir=d)
check(wait("check_status", d, ("done", "failed")).get("verdict") == "pass", "read check passed")
check([j["step"] for j in do("scripts", dir=d)["result"]][-1] == "reports", "the reports step is the last job of the chain")
run = do("run_start", dir=d)["result"]["run_dir"]
st = wait("run_status", d, ("done", "failed"), run_dir=run)
check(st["state"] == "done", "full run finished: " + ", ".join("%s=%s" % (s["step"], s["state"]) for s in st["steps"]))

# ---- the reports exist
rep = os.path.join(run, "ngsflow_out", "reports")
res = do("results", dir=d, run_dir=run)["result"]
check(res["ready"], "the run has a run report")
check(all(s["plot"] for s in res["sections"]), "all six plots were made: " + ", ".join(s["key"] for s in res["sections"] if s["plot"]))
check(all(os.path.exists(os.path.join(rep, s["key"] + ".pdf")) for s in res["sections"]), "every plot also exists as PDF")
check(len(res["combined"]) == 2, "one combined-counts table per library file: " + ", ".join(res["combined"]))
check("PEAR" in res["methods"] and "cutadapt" in res["methods"], "methods paragraph written: " + res["methods"][:160] + "...")

# ---- and agree with each other
pm = {r["sample"]: r for r in rows(os.path.join(rep, "percent_matching.csv"))}
check(sorted(pm) == sorted(NAMES), "reports use the sample names typed in the wizard")
ok = all(abs(float(r["percent_matching"]) - 100.0 * int(r["reads_matching_library"]) / int(r["reads_after_PEAR_and_cutadapt"])) < 0.006 for r in pm.values())
check(ok, "percent matching = reads matching the library / reads after PEAR and cutadapt: " + ", ".join("%s %s%%" % (k, v["percent_matching"]) for k, v in pm.items()))
ok = all(abs(float(r["percent_library_coverage"]) - 100.0 * int(r["library_sequences_seen"]) / int(r["library_sequences_total"])) < 0.006 for r in pm.values())
check(ok, "library coverage = library sequences seen / sequences in the library: " + ", ".join("%s %s%%" % (k, v["percent_library_coverage"]) for k, v in pm.items()))
fun = {r["sample"]: r for r in rows(os.path.join(rep, "read_funnel.csv"))}
check(all(int(r["read_pairs"]) >= int(r["merged_by_PEAR"]) >= int(r["adapters_found_by_cutadapt"]) >= int(r["matched_library"]) > 0 for r in fun.values()),
      "the read funnel only ever goes down: " + ", ".join("%s %s>%s>%s>%s" % (k, v["read_pairs"], v["merged_by_PEAR"], v["adapters_found_by_cutadapt"], v["matched_library"]) for k, v in fun.items()))
check(all(int(r["merged_by_PEAR"]) > int(r["adapters_found_by_cutadapt"]) and int(pm[k]["reads_after_PEAR_and_cutadapt"]) == int(r["merged_by_PEAR"]) for k, r in fun.items()),
      "reads without adapters are kept (standard setting) but still counted as not found, in the funnel")
chk = do("check_status", dir=d)["result"]
check(all(s.get("flank_found_pct") is not None and s["flank_found_pct"] < 100 for s in chk["samples"]),
      "the read check reports the true share of reads with adapters: " + ", ".join("%s %s%%" % (s["name"], s["flank_found_pct"]) for s in chk["samples"]))
um = {r["sample"]: r for r in rows(os.path.join(rep, "unmatched_translated.csv"))}
cats = ["synonymous", "amino_acid_change", "premature_stop", "not_multiple_of_three", "other"]
check(all(sum(int(um[n][k + "_reads"]) for k in cats) == int(um[n]["unmatched_reads"]) == int(pm[n]["reads_not_matching"]) for n in NAMES),
      "every unmatched read is in exactly one category, and they add up to the reads not matching")
lens = {n: [0, 0] for n in NAMES}
for r in rows(os.path.join(rep, "read_lengths.csv")):
    lens[r["sample"]][0] += int(r["matched_reads"])
    lens[r["sample"]][1] += int(r["unmatched_reads"])
check(all(lens[n] == [int(pm[n]["reads_matching_library"]), int(pm[n]["reads_not_matching"])] for n in NAMES), "read-length table adds up to the matched and unmatched reads")
totals = {n: 0 for n in NAMES}
seen_any = 0
for src in LIBFILES:
    out = os.path.join(rep, "combined_counts_%s.csv" % os.path.basename(src)[:-4])
    with open(src, newline="") as a, open(out, newline="") as b:
        ra, rb = list(csv.reader(a)), list(csv.reader(b))
    if len(rb) == len(ra) + 1:                      # a library file without a header row gets one in the combined table
        ra = [rb[0][:len(ra[0])]] + ra
    check(len(ra) == len(rb) and all(y[:len(x)] == x for x, y in zip(ra, rb)), "%s: every library row kept, in the original order (%d rows)" % (os.path.basename(out), len(rb)))
    check(rb[0][-3:] == NAMES, "%s: one count column per sample" % os.path.basename(out))
    for row in rb[1:]:
        vals = [int(x) for x in row[-3:]]
        seen_any += 1 if any(vals) else 0
        for n, v in zip(NAMES, vals):
            totals[n] += v
check(all(totals[n] == int(pm[n]["reads_matching_library"]) for n in NAMES), "combined counts add up to the reads matching the library: %s" % totals)
pooled = rows(os.path.join(rep, "library_coverage_pooled.csv"))
check(sum(int(r["library_sequences_seen_in_any_sample"]) for r in pooled) == seen_any, "pooled coverage agrees with the combined counts (%d sequences seen in any sample)" % seen_any)

# ---- served to the page
f = lambda name, **kw: c.get("/api/file", params=dict(dir=d, run=run, name=name, **kw))
check(f("percent_matching.png").headers["content-type"] == "image/png" and f("percent_matching.png").content[:4] == b"\x89PNG", "plots are served as images")
check("attachment" in f("percent_matching.csv", download=1).headers.get("content-disposition", ""), "tables download as files")
html = f("run_report.html").text
check(all(n in html for n in NAMES) and "http://" not in html.replace("http://www.w3.org", "") and "https://" not in html, "run report is one self-contained page")
check(f("../../project.yaml").status_code == 404 and f("project.yaml").status_code == 404, "files outside the reports folder are refused")
comb = res["combined"][0]
t = do("table", dir=d, run_dir=run, name=comb, sort=NAMES[2], desc=True, size=20)["result"]
col = [int(r[-1]) for r in t["rows"]]
check(len(col) == 20 and col == sorted(col, reverse=True) and col[0] > 0, "combined counts can be sorted by a sample on the server (top count %d of %d rows)" % (col[0], t["total"]))
top_name = t["rows"][0][0]
t = do("table", dir=d, run_dir=run, name=comb, q=top_name)["result"]
check(0 < t["total"] < 50 and any(r[0] == top_name for r in t["rows"]), "and searched (%r: %d rows)" % (top_name, t["total"]))

# ---- run.json and an exact rerun
rj = json.load(open(os.path.join(run, "run.json")))
check(all(k in rj for k in ("parameters", "inputs", "tool_versions", "job_ids")), "run.json records settings, input checksums, tool versions and job numbers: " + json.dumps(rj.get("tool_versions")))
new = do("rerun", dir=d, run_dir=run)["result"]["run_dir"]
check(new != run and os.path.dirname(new) == os.path.dirname(run), "rerun made a new run folder next to the first: " + os.path.basename(new))
st = wait("run_status", d, ("done", "failed"), run_dir=new)
check(st["state"] == "done", "rerun finished")
cnt = sorted(os.listdir(os.path.join(run, "ngsflow_out", "counts")))
same = [x for x in cnt if sha(os.path.join(run, "ngsflow_out", "counts", x)) == sha(os.path.join(new, "ngsflow_out", "counts", x))]
check(len(same) == len(cnt) > 0, "rerun counts are byte-identical (%d of %d files)" % (len(same), len(cnt)))
tabs = sorted(x for x in os.listdir(rep) if x.endswith(".csv"))
diff = [x for x in tabs if sha(os.path.join(rep, x)) != sha(os.path.join(new, "ngsflow_out", "reports", x))]
check(not diff, "rerun report tables are byte-identical (%d tables)%s" % (len(tabs), "" if not diff else "; differ: " + ", ".join(diff)))
check(len(do("open", dir=d)["project"]["runs"]) == 2, "both runs are listed in the project")
print("\n%s" % ("ALL PASSED" if not failures else "%d FAILED" % len(failures)), flush=True)
sys.exit(1 if failures else 0)
