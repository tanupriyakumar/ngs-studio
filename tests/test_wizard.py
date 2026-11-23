"""The wizard's logic: projects, files, multi-file libraries, the one-library rule, adapters, materialize."""
import csv
import os

import pytest
import yaml

from studio import wizard as wz
from test_slurm_fake import fake      # noqa: F401

F5, F3 = "GGGTCGGCTTCGCATACG", "CACGAGGGTGGAGGTTCC"


@pytest.fixture
def env(tmp_path, monkeypatch, fake):
    base = tmp_path / "base"
    data = base / "data"
    data.mkdir(parents=True)
    monkeypatch.setattr(wz, "HOME", str(tmp_path / "home"))
    monkeypatch.setenv("CDNA_STUDIO_BASE", str(base))
    monkeypatch.setenv("SLURM_JOB_ACCOUNT", "p11111")
    for s in ("001-TP-A1_S1", "002-TP-A2_S2", "024-SV-C1_S3"):
        for r in ("R1", "R2"):
            (data / ("%s_L001_%s_001.fastq.gz" % (s, r))).write_bytes(b"x" * 100)
    def lib(name, inserts):
        p = data / name
        p.write_text("".join("seq%d,%s%s%s\n" % (i, F5, ins, F3) for i, ins in enumerate(inserts)))
        return str(p)
    libs = [lib("lib_a1.csv", ["ACGTACGTACGTAACC" * 3, "TTGGCCAATTGGCCAA" * 3]), lib("lib_a2.csv", ["GATTACAGATTACAGA" * 3]),
            lib("lib_b.csv", ["CCCCAAAATTTTGGGG" * 3])]
    return {"data": str(data), "libs": libs, "base": str(base)}


def make(env):
    st = wz.create("My project")
    wz.add_files(st, env["data"])
    return st


def test_projects_are_saved_under_the_base_folder_and_reopen(env):
    st = make(env)
    assert st["dir"] == os.path.realpath(os.path.join(env["base"], "My_project"))
    assert [p["name"] for p in wz.projects()] == ["My project"]
    assert wz.create("My project")["dir"] == st["dir"]            # same name reopens, never overwrites
    assert len(wz.load(st["dir"])["samples"]) == 3


def test_default_base_is_next_to_the_downloaded_tool(monkeypatch, tmp_path):
    monkeypatch.delenv("CDNA_STUDIO_BASE", raising=False)
    monkeypatch.setattr(wz, "HOME", str(tmp_path / "home"))
    assert wz.base_dir() == os.path.join(os.path.dirname(wz.manifest.REPO), "cdna_studio_projects")
    assert wz.set_base(str(tmp_path / "elsewhere")) == wz.base_dir()


def test_files_are_paired_named_and_not_added_twice(env):
    st = make(env)
    assert [s["name"] for s in st["samples"]] == ["001-TP-A1", "002-TP-A2", "024-SV-C1"]   # names like these are kept as they are
    assert wz.add_files(st, env["data"]) == {"added": 0, "skipped": 3}


def test_browser_stays_inside_the_users_spaces(env):
    assert wz.browse(env["data"])["pairs"] == 3
    with pytest.raises(wz.UserError):
        wz.browse("/etc")
    with pytest.raises(wz.UserError):
        wz.library_look("/etc/passwd")


def test_sample_names_must_be_unique_and_simple(env):
    st = make(env)
    ids = [s["id"] for s in st["samples"]]
    with pytest.raises(wz.UserError) as e:
        wz.set_samples(st, [{"id": ids[0], "name": "same"}, {"id": ids[1], "name": "same"}])
    assert "own name" in str(e.value)
    with pytest.raises(wz.UserError):
        wz.set_samples(st, [{"id": ids[0], "name": "has space"}])
    wz.set_samples(st, [{"id": ids[0], "name": "R1_input", "group": "TP"}])
    assert wz.load(st["dir"])["samples"][0]["group"] == "TP"


def test_a_library_can_be_several_files_and_a_sample_uses_exactly_one_library(env):
    st = make(env)
    a = wz.library_add(st, env["libs"][0], 1, 0, name="Pool A")
    wz.library_add(st, env["libs"][1], 1, 0, library_id=a["id"])
    assert all(s["library"] == a["id"] for s in st["samples"])               # one library: everyone uses it
    b = wz.library_add(st, env["libs"][2], 1, 0, name="Pool B")
    assert [len(l["files"]) for l in st["libraries"]] == [2, 1]
    sid = st["samples"][2]["id"]
    with pytest.raises(wz.UserError) as e:
        wz.set_samples(st, [{"id": sid, "library": [a["id"], b["id"]]}])
    assert "only one library" in str(e.value)
    wz.set_samples(st, [{"id": sid, "library": b["id"]}])
    with pytest.raises(wz.UserError):
        wz.library_add(st, env["libs"][0], 1, 0)                             # same file twice
    wz.library_remove(st, b["id"])
    assert wz.load(st["dir"])["samples"][2]["library"] is None              # its samples are freed, not silently moved
    assert any("no library yet" in p["text"] for p in wz.problems(wz.load(st["dir"])))


def test_library_adapters_are_detected_per_library_across_its_files(env):
    st = make(env)
    a = wz.library_add(st, env["libs"][0], 1, 0)
    wz.library_add(st, env["libs"][1], 1, 0, library_id=a["id"])
    b = wz.library_add(st, env["libs"][2], 1, 0)
    r = wz.library_detect(st, a["id"])
    assert r["found"] and r["start"] == F5 and r["end"] == F3
    assert "all 2 files of this library" in r["message"]
    libs = {l["id"]: l for l in wz.load(st["dir"])["libraries"]}
    assert libs[a["id"]]["own"]["start"] == F5 and libs[b["id"]]["own"]["start"] == ""      # only that library changed


def test_each_library_has_its_own_read_adapters_and_file_adapters(env):
    st = make(env)
    a = wz.library_add(st, env["libs"][0], 1, 0, name="Pool A")
    b = wz.library_add(st, env["libs"][2], 1, 0, name="Pool B")
    wz.set_samples(st, [{"id": st["samples"][2]["id"], "library": b["id"]}] + [{"id": s["id"], "library": a["id"]} for s in st["samples"][:2]])
    wz.set_library(st, a["id"], adapters={"five": "TCGGCTTCGCATACG", "three": "CACGAGGGTGGAGGT"}, own={"mode": "have", "start": F5, "end": F3})
    wz.set_library(st, b["id"], adapters={"five": "GATATGACCACGGAGGAGGAC", "three": "GGTGAGGCGACCGAGGGTGAC"}, own={"mode": "none"})
    cfg = yaml.safe_load(open(wz.materialize(wz.load(st["dir"]))))
    sa, sb = cfg["adapter_sets"][a["id"]], cfg["adapter_sets"][b["id"]]
    assert sa["five_prime_flank"] == "TCGGCTTCGCATACG" and sb["five_prime_flank"] == "GATATGACCACGGAGGAGGAC"
    assert sa["libraries"][0]["strip_5p"] == F5 and sb["libraries"][0]["trim_start"] == 0
    with pytest.raises(wz.UserError):
        wz.set_library(st, a["id"], name="pool b")                 # names stay unique
    wz.set_library(st, b["id"], adapters={"five": "", "three": ""})
    assert any("Pool B" in p["text"] and "adapters" in p["text"] for p in wz.problems(wz.load(st["dir"])))


def _ready(env):
    st = make(env)
    a = wz.library_add(st, env["libs"][0], 1, 0, name="Pool A")
    wz.library_add(st, env["libs"][1], 1, 0, library_id=a["id"])
    b = wz.library_add(st, env["libs"][2], 1, 0, name="Pool B")
    wz.set_samples(st, [{"id": st["samples"][2]["id"], "library": b["id"]}])
    wz.set_settings(st, adapters={"five": "tcggcttcgcatacg", "three": "CACGAGGGTGGAGGT"}, lib_adapters={"mode": "have", "start": F5, "end": F3})
    return wz.load(st["dir"]), a, b


def test_materialize_writes_what_the_engine_needs(env):
    st, a, b = _ready(env)
    cfg = yaml.safe_load(open(wz.materialize(st)))
    assert set(cfg["adapter_sets"]) == {a["id"], b["id"]}
    seta = cfg["adapter_sets"][a["id"]]
    assert seta["five_prime_flank"] == "TCGGCTTCGCATACG" and len(seta["libraries"]) == 2
    assert all(l["strip_5p"] == F5 and l["strip_3p"] == F3 for l in seta["libraries"])
    rows = list(csv.DictReader(open(os.path.join(st["dir"], "samples.csv"))))
    assert [r["adapters"] for r in rows] == [a["id"], a["id"], b["id"]]       # each sample -> its one library
    assert cfg["slurm"]["account"] == "p11111" and cfg["slurm"]["partition"] == "short"
    wz.set_settings(st, lib_adapters={"mode": "none"})
    cfg = yaml.safe_load(open(wz.materialize(wz.load(st["dir"]))))
    assert all(l["trim_start"] == 0 and "strip_5p" not in l for s in cfg["adapter_sets"].values() for l in s["libraries"])


def test_review_and_run_use_the_runner(env, fake):
    st, a, b = _ready(env)
    r = wz.review(st)
    assert r["ready"] and r["samples"] == 3 and [l["samples"] for l in r["libraries"]] == [2, 1]
    assert [j["step"] for j in wz.scripts(st)] == ["prepare", "check", "merge", "count", "summary", "reports"]
    assert not fake.exists()                                                  # showing scripts submits nothing
    chk = wz.start_check(st)
    assert os.path.basename(chk["run_dir"]).startswith("check_")
    assert len([l for l in fake.read_text().splitlines() if l.startswith("sbatch")]) == 2      # prepare + check only
    run = wz.start_run(wz.load(st["dir"]))
    assert os.path.isdir(run["run_dir"]) and len(wz.load(st["dir"])["runs"]) == 1


def test_missing_things_are_explained(env):
    st = make(env)
    texts = " ".join(p["text"] for p in wz.problems(st))
    assert "reference library" in texts
    with pytest.raises(wz.UserError):
        wz.start_run(st)
    lib = wz.library_add(st, env["libs"][0], 1, 0)
    with pytest.raises(wz.UserError) as e:
        wz.set_library(st, lib["id"], adapters={"five": "ACGTXX"})
    assert "A, C, G, T" in str(e.value)


def test_names_can_be_downloaded_filled_in_and_uploaded(env):
    st, a, b = _ready(env)
    text = wz.samples_csv(st)
    assert text.splitlines()[0] == "file_sample,name,group"
    lines = text.splitlines()
    first = lines[1].split(",")
    lines[1] = ",".join([first[0], "Round1_A1", "TP"])
    assert first[1] == "001-TP-A1"
    r = wz.import_samples_csv(st, "\n".join(lines + ["not_a_sample,x,"]))
    assert r["updated"] == 3 and r["unknown"] == ["not_a_sample"]
    s0 = wz.load(st["dir"])["samples"][0]
    assert (s0["name"], s0["group"], s0["library"]) == ("Round1_A1", "TP", a["id"])     # the library is not touched by the CSV
    with pytest.raises(wz.UserError):
        wz.import_samples_csv(st, "wrong,columns\n1,2\n")


def test_moved_raw_files_can_be_relinked(env, tmp_path):
    st = make(env)
    new = os.path.join(env["base"], "moved")
    os.rename(env["data"], new)
    assert any("file not found" in p["text"] for p in wz.problems(st))
    r = wz.relink(st, new)
    assert r == {"relinked": 3, "still_missing": []}
    assert not any("file not found" in p["text"] for p in wz.problems(wz.load(st["dir"])))


def test_no_shared_adapter_is_reported_as_none(env, tmp_path):
    st = make(env)
    p = os.path.join(env["data"], "plain.csv")
    import random
    random.seed(3)
    open(p, "w").write("".join("s%d,%s\n" % (i, "".join(random.choice("ACGT") for _ in range(60))) for i in range(200)))
    lib = wz.library_add(st, p, 1, 0)
    r = wz.library_detect(st, lib["id"])
    assert r["found"] is False and "no adapters" in r["message"]


def test_wrong_paths_are_explained(env):
    with pytest.raises(wz.UserError) as e:
        wz.browse("projects/p30802")
    assert "starts with /" in str(e.value)
    with pytest.raises(wz.UserError) as e:
        wz.library_look(os.path.join(env["base"], "nope", "lib.csv"))
    assert "nothing called 'nope'" in str(e.value) and "Browse" in str(e.value)
    r = wz.browse(env["data"], files=True)
    assert [f["name"] for f in r["files"]] == ["lib_a1.csv", "lib_a2.csv", "lib_b.csv"]       # the library picker lists table files


def test_standard_commands_have_no_extra_flags(env):
    st, a, b = _ready(env)
    c = wz.commands(st)
    assert len(c) == 2 and [l["program"] for l in c[0]["lines"]] == ["PEAR", "cutadapt"]
    assert c[0]["lines"][0]["text"] == "pear -j 4 -f SAMPLE_R1.fastq.gz -r SAMPLE_R2.fastq.gz -o SAMPLE"      # PEAR's own defaults
    cut = c[0]["lines"][1]["text"]
    assert "-e 0.2 " in cut and "--discard-untrimmed" not in cut and " -m " not in cut and " -q " not in cut
    cfg = yaml.safe_load(open(wz.materialize(st)))
    assert cfg["merge"]["pear_args"] == [] and all(s["cutadapt_extra_args"] == [] and s["error_rate"] == 0.2 for s in cfg["adapter_sets"].values())


def test_expert_options_reach_the_commands_and_the_engine(env):
    from ngsflow import construct
    st, a, b = _ready(env)
    wz.set_settings(st, advanced={"pear_min_overlap": "20", "pear_max_length": 300, "pear_pvalue": "0.05", "pear_extra": "-u 0",
                                  "error_rate": 0.15, "cut_min_overlap": 12, "cut_discard": True, "cut_min_length": 30, "cut_extra": "--max-n 0"})
    c = wz.commands(st)[0]["lines"]
    assert c[0]["text"].endswith("-o SAMPLE -v 20 -m 300 -p 0.05 -u 0")
    assert "-e 0.15 -O 12 --discard-untrimmed" in c[1]["text"] and "-m 30 --max-n 0" in c[1]["text"]
    cfg = yaml.safe_load(open(wz.materialize(st)))
    assert cfg["merge"]["pear_args"] == ["-v", "20", "-m", "300", "-p", "0.05", "-u", "0"]
    view = construct.for_sample(cfg, {"id": "x", "adapters": a["id"]})
    args, _ = construct.cutadapt_args(view)
    assert args[2:6] == ["-e", "0.15", "-O", "12"] and "--discard-untrimmed" in args and args[-4:] == ["-m", "30", "--max-n", "0"]
    assert wz.load(st["dir"])["check"] is None or wz.setup_hash(st) != (st["check"] or {}).get("setup")   # changing them asks for a new read check


def test_expert_options_are_checked(env):
    st, a, b = _ready(env)
    for bad, word in (({"pear_extra": "-o elsewhere"}, "itself"), ({"cut_extra": "--cores=8"}, "itself"), ({"pear_pvalue": 0.5}, "p-values"),
                      ({"pear_min_overlap": -1}, "negative"), ({"cut_extra": "'oops"}, "quote"), ({"cut_min_length": 50, "cut_max_length": 10}, "shorter"),
                      ({"pear_min_length": "many"}, "numbers")):
        with pytest.raises(wz.UserError) as e:
            wz.set_settings(st, advanced=bad)
        assert word in str(e.value)


def test_older_projects_get_the_new_options_and_keep_their_own_values(env):
    st, a, b = _ready(env)
    st["advanced"] = {"error_rate": 0.1, "read_trim_start": 0, "read_trim_end": 0, "keep_intermediate": False}
    assert wz.public(st)["advanced"]["error_rate"] == 0.1 and wz.public(st)["advanced"]["pear_min_overlap"] == 10
    assert "-e 0.1 " in wz.commands(st)[0]["lines"][1]["text"]
