"""Login-node guard: pipeline code and the GUI server only run inside a Slurm job on a compute node.

Two independent checks (PRD, "Cluster rules"):
  1. SLURM_JOB_ID must be set (we are inside a job).
  2. The hostname must not look like a login node (quser* on Quest; compute nodes are qnode*).
"""
import os
import re
import socket
import sys

LOGIN_HOST = re.compile(r"^quser\d*", re.I)

MESSAGE = """\
This part of cDNA Display Studio only runs inside a Slurm job on a compute node, never on a login node.
%s
To start the tool the right way, type:   ngs-studio
(Pipeline steps are started for you by the tool; you never need to run them yourself.)"""


class NotOnComputeNode(RuntimeError):
    pass


def check(environ=None, hostname=None):
    """Raise NotOnComputeNode with a plain-language reason if this is not a Slurm job on a compute node."""
    environ = os.environ if environ is None else environ
    hostname = socket.gethostname() if hostname is None else hostname
    if not environ.get("SLURM_JOB_ID"):
        raise NotOnComputeNode(MESSAGE % "Reason: this was started directly instead of through the job scheduler.")
    if LOGIN_HOST.match(hostname.split(".")[0]):
        raise NotOnComputeNode(MESSAGE % ("Reason: this machine (%s) is a login node." % hostname))


def require_compute_node():
    """Call first thing in every entry point that computes. Exits with status 3 and a readable message."""
    try:
        check()
    except NotOnComputeNode as e:
        sys.stderr.write(str(e) + "\n")
        sys.exit(3)
