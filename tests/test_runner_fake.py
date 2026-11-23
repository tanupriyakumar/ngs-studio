"""The runner against the fake scheduler: chain, array cap, resume without repeats, cancel, status."""
import os

import pytest
import yaml

from ngsflow import runner
from test_slurm_fake import fake      # noqa: F401  (the fake-scheduler fixture)


@pytest.fixture
def project(tmp_path):
    fq = tmp_path / "fastq"
    fq.mkdir()
    for s in ("A_S1", "B_S2", "C_S3"):
        for r in ("R1", "R2"):
            (fq / ("%s_L001_%s_001.fastq.gz" % (s, r))).write_bytes(b"")
    p = tmp_path / "proj" / "project.yaml"
    p.parent.mkdir()
    p.write_text(yaml.safe_dump({"project": "t", "slurm": {"account": "p11111", "partition": "short"}, "fastq_dir": str(fq),
                                 "construct": {"five_prime_flank": "ACGTACGTAC", "three_prime_flank": "TTGGCCAATT"},
                                 "merge": {"mode": "pear"}, "count": {}}))
    return str(p)


def calls(log):
    return [l for l in log.read_text().splitlines() if l.startswith("sbatch")]


def test_start_submits_the_whole_chain_in_order(fake, project):
    run_dir, jobs = runner.start(project, run_id="r1")
    assert [j["step"] for j in jobs] == ["prepare", "check", "merge", "count", "summary", "reports"]
    c = calls(fake)
    assert "--dependency" not in c[0]
    for i in range(1, len(jobs)):
        assert "--dependency=afterok:%s" % jobs[i - 1]["job_id"] in c[i]
    merge = open(jobs[2]["script"]).read()
    assert "#SBATCH --array=1-3%20" in merge                       # one task per sample, capped
    assert "#SBATCH --account=p11111" in merge and "#SBATCH --time=" in merge and "#SBATCH --partition=short" in merge
    assert os.path.exists(os.path.join(run_dir, "run_state.json"))  # state is on disk, not in memory
    assert oct(os.stat(run_dir).st_mode)[-3:] == "700"              # owner-only by default


def test_raw_data_folder_is_never_written_to(fake, project):
    fq = yaml.safe_load(open(project))["fastq_dir"]
    before = sorted(os.listdir(fq))
    runner.start(project, run_id="r1")
    assert sorted(os.listdir(fq)) == before


def _mark(run_dir, *names):
    d = os.path.join(run_dir, "ngsflow_out", ".done")
    os.makedirs(d, exist_ok=True)
    for n in names:
        open(os.path.join(d, n), "w").close()


def test_resume_repeats_only_what_did_not_finish(fake, project, monkeypatch):
    run_dir, _ = runner.start(project, run_id="r1")
    _mark(run_dir, "prepare", "check", "merge.1", "merge.2", "merge.3", "count.1", "count.3")   # count task 2 failed
    monkeypatch.setattr(runner.slurm, "status", lambda ids: {})                                   # nothing left in the queue
    fake.write_text("")
    jobs = runner.resume(run_dir)
    assert [j["step"] for j in jobs] == ["count", "summary", "reports"]
    assert jobs[0]["tasks"] == [2]
    assert "#SBATCH --array=2%20" in open(jobs[0]["script"]).read()
    assert len(calls(fake)) == 3


def test_resume_refuses_while_jobs_are_still_queued(fake, project, monkeypatch):
    run_dir, jobs = runner.start(project, run_id="r1")
    monkeypatch.setattr(runner.slurm, "status", lambda ids: {jobs[0]["job_id"]: ["RUNNING"]})
    with pytest.raises(SystemExit) as e:
        runner.resume(run_dir)
    assert "still has jobs" in str(e.value)


def test_status_reports_each_step_in_words(fake, project, monkeypatch):
    run_dir, jobs = runner.start(project, run_id="r1")
    ids = {j["step"]: j["job_id"] for j in jobs}
    _mark(run_dir, "prepare", "check", "merge.1")
    monkeypatch.setattr(runner.slurm, "status", lambda q: {ids["merge"]: ["RUNNING"], ids["count"]: ["PENDING"], ids["summary"]: ["PENDING"], ids["reports"]: ["PENDING"]})
    st = runner.status(run_dir)
    assert [(s["step"], s["state"]) for s in st["steps"]] == [("prepare", "done"), ("check", "done"), ("merge", "running"),
                                                               ("count", "queued"), ("summary", "queued"), ("reports", "queued")]
    assert st["steps"][2]["done"] == 1 and st["steps"][2]["total"] == 3
    monkeypatch.setattr(runner.slurm, "status", lambda q: {ids["merge"]: ["OUT_OF_MEMORY", "COMPLETED"]})
    st = runner.status(run_dir)
    assert st["state"] == "failed"
    assert [s["state"] for s in st["steps"]][2:] == ["failed"] + ["waiting for an earlier step"] * 3


def test_cancel_cancels_all_of_this_runs_jobs(fake, project):
    run_dir, jobs = runner.start(project, run_id="r1")
    fake.write_text("")
    cancelled = runner.cancel(run_dir)
    assert cancelled == [j["job_id"] for j in jobs]
    assert fake.read_text().strip() == "scancel " + " ".join(cancelled)


def test_dry_run_writes_scripts_but_submits_nothing(fake, project):
    run_dir, jobs = runner.start(project, run_id="r1", dry_run=True)
    assert len(jobs) == 6 and all(os.path.exists(j["script"]) for j in jobs)
    assert not fake.exists()


@pytest.mark.parametrize("command, should_finish", [
    ("true", True),
    ("false", False),
    ('bash -c "exit 1" && echo never', False),        # set -e alone would miss this one
    ("true && false", False),
    ("true && true", True),
])
def test_a_step_is_marked_done_only_if_its_whole_command_succeeds(fake, project, tmp_path, command, should_finish):
    import subprocess
    m = tmp_path / "one_step.yaml"
    m.write_text(yaml.safe_dump({"manifest_version": "t", "steps": [
        {"name": "only", "command": command, "slurm": {"cpus": 1, "mem": "1G", "time": "0:05:00"}}]}))
    run_dir, jobs = runner.start(project, manifest_path=str(m), run_id="r1", dry_run=True)
    r = subprocess.run(["bash", jobs[0]["script"]], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    marker = os.path.join(run_dir, "ngsflow_out", ".done", "only")
    assert (r.returncode == 0) == should_finish
    assert os.path.exists(marker) == should_finish


def test_the_run_folder_is_self_contained(fake, project):
    """Jobs read the run's own frozen project.yaml, so it must name the tools and the python to use."""
    run_dir, _ = runner.start(project, run_id="r1")
    frozen = yaml.safe_load(open(os.path.join(run_dir, "project.yaml")))
    m = runner.manifest.load()
    assert frozen["tools"]["pear"] == m["tools"]["pear"] and frozen["tools"]["cutadapt"] == m["tools"]["cutadapt"]
    assert frozen["tools"]["python"]
