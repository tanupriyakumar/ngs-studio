"""PRD: 'An automated test confirms that pipeline code refuses to start when SLURM_JOB_ID is unset.'"""
import os
import subprocess
import sys

import pytest

from ngsflow import guard

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_check_passes_inside_a_job_on_a_compute_node():
    guard.check(environ={"SLURM_JOB_ID": "123"}, hostname="qnode0017")


def test_check_refuses_without_a_job():
    with pytest.raises(guard.NotOnComputeNode) as e:
        guard.check(environ={}, hostname="qnode0017")
    assert "ngs-studio" in str(e.value)            # tells the user how to launch correctly


@pytest.mark.parametrize("host", ["quser42", "quser44.ci.northwestern.edu", "QUSER31"])
def test_check_refuses_on_a_login_node_even_inside_a_job(host):
    with pytest.raises(guard.NotOnComputeNode) as e:
        guard.check(environ={"SLURM_JOB_ID": "123"}, hostname=host)
    assert "login node" in str(e.value)


def _run(module, args):
    env = {k: v for k, v in os.environ.items() if not k.startswith("SLURM_")}     # as if started by hand
    env["PYTHONPATH"] = REPO
    return subprocess.run([sys.executable, "-m", module] + args, env=env, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True, timeout=60)


def test_pipeline_worker_refuses_to_start_without_slurm_job_id(tmp_path):
    r = _run("ngsflow.worker", [str(tmp_path / "project.yaml"), "summary"])
    assert r.returncode == 3
    assert "never on a login node" in r.stderr
    assert "Traceback" not in r.stderr               # plain language, not a stack trace


def test_gui_server_refuses_to_start_without_slurm_job_id(tmp_path):
    r = _run("studio.server", ["--session-file", str(tmp_path / "s.txt")])
    assert r.returncode == 3
    assert "never on a login node" in r.stderr
    assert not (tmp_path / "s.txt").exists()         # nothing was started
