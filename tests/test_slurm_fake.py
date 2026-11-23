"""The Slurm module against a fake scheduler (small shell scripts placed first on PATH)."""
import os
import stat

import pytest

from ngsflow import slurm


@pytest.fixture
def fake(tmp_path, monkeypatch):
    log = tmp_path / "calls.log"
    scripts = {
        "sbatch": 'echo "sbatch $*" >> "$FAKE_LOG"; n=$(( $(cat "$FAKE_N" 2>/dev/null || echo 100) + 1 )); echo $n > "$FAKE_N"; echo "$n;quest"',
        "squeue": 'echo "squeue $*" >> "$FAKE_LOG"; echo "101|RUNNING"; echo "102_1|PENDING"; echo "102_2|RUNNING"',
        "sacct": 'echo "sacct $*" >> "$FAKE_LOG"; echo "103|COMPLETED"; echo "104|OUT_OF_MEMORY"',
        "scancel": 'echo "scancel $*" >> "$FAKE_LOG"',
        "sinfo": 'echo "short|4:00:00"; echo "normal|2-00:00:00"; echo "long|7-00:00:00"; echo "b9999|infinite"',
        "groups": 'echo "users p11111 b9999 b8888 e30000 a9009 somelab"',
    }
    for name, body in scripts.items():
        p = tmp_path / name
        p.write_text("#!/bin/bash\n" + body + "\n")
        p.chmod(p.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ["PATH"])
    monkeypatch.setenv("FAKE_LOG", str(log))
    monkeypatch.setenv("FAKE_N", str(tmp_path / "n"))
    slurm.SUBMITTED.clear()
    return log


def cfg(tmp_path):
    return {"project": "t", "workdir": str(tmp_path / "out"), "_path": str(tmp_path / "project.yaml"),
            "slurm": {"account": "p11111", "partition": "short", "merge": {"cpus": 2, "mem": "1G", "time": "0:10:00"}}}


def test_every_script_sets_account_partition_and_time(fake, tmp_path):
    script = slurm.write_script(cfg(tmp_path), "merge", "echo hi", array="1-3")
    text = open(script).read()
    for needed in ("#SBATCH --account=p11111", "#SBATCH --partition=short", "#SBATCH --time=0:10:00", "#SBATCH --array=1-3"):
        assert needed in text


def test_steps_are_chained_with_afterok(fake, tmp_path):
    c = cfg(tmp_path)
    first = slurm.submit(slurm.write_script(c, "merge", "echo a"))
    second = slurm.submit(slurm.write_script(c, "count", "echo b"), depend=[first])
    assert (first, second) == ("101", "102")
    calls = fake.read_text().splitlines()
    assert "--dependency" not in calls[0]
    assert "--dependency=afterok:101" in calls[1]
    assert [s for s, _ in slurm.SUBMITTED] == ["merge", "count"]


def test_dry_run_submits_nothing(fake, tmp_path):
    slurm.submit(slurm.write_script(cfg(tmp_path), "merge", "echo a"), dry_run=True)
    assert not fake.exists()


def test_status_is_one_batched_queue_call_then_accounting_for_finished_jobs(fake):
    st = slurm.status(["101", "102", "103", "104"])
    assert st == {"101": ["RUNNING"], "102": ["PENDING", "RUNNING"], "103": ["COMPLETED"], "104": ["OUT_OF_MEMORY"]}
    calls = fake.read_text().splitlines()
    assert len([c for c in calls if c.startswith("squeue")]) == 1
    assert "101,102,103,104" in calls[0]
    assert "103,104" in calls[1] and "101" not in calls[1]


def test_cancel(fake):
    slurm.cancel(["101", "102"])
    assert fake.read_text().strip() == "scancel 101 102"


def test_accounts_come_from_groups_and_skip_classroom_and_a9009(fake):
    assert slurm.accounts() == ["b8888", "b9999", "p11111"]


def test_partition_rules(fake):
    assert [p for p, _ in slurm.partitions("p11111")] == ["short", "normal", "long"]
    assert slurm.suggest_partition("p11111", 0.5) == "short"
    assert slurm.suggest_partition("p11111", 30) == "normal"
    assert slurm.suggest_partition("p11111", 100) == "long"
    assert slurm.partitions("b9999") == [("b9999", float("inf"))]       # Priority Access: its own partition only
    assert slurm.suggest_partition("b8888", 1) is None                   # no partition for it: not selectable
