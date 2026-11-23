"""Turn a few plain answers into Slurm resources.

Heuristics, calibrated loosely on one large SpyCatcher sample (~150M read pairs merged in ~2.7h
on 8 CPUs) with a 2x safety margin. They are deliberately generous: a job that gets killed for
time wastes more than one that asks for extra. Re-calibrate from `sacct` once you have real runs.
"""
import math
import os

READS_M = {"small": 3, "medium": 20, "large": 80, "huge": 200}   # million read pairs / sample
PEAR_MREADS_PER_HOUR = 15.0   # at 8 CPUs
COUNT_MREADS_PER_HOUR = 25.0


def _hms(hours):
    h = max(1, math.ceil(hours))
    return "%d:00:00" % h


def estimate(depth, library_bytes=0, urgent=False, fastq_bytes_per_sample=None):
    """depth: key of READS_M. fastq_bytes_per_sample (gz R1+R2) overrides depth when known."""
    reads = READS_M[depth]
    if fastq_bytes_per_sample:
        reads = max(0.5, fastq_bytes_per_sample / 80.0 / 1e6)    # ~80 bytes of gz per read pair
    merge_h = max(1.0, 2 * reads / PEAR_MREADS_PER_HOUR)
    count_h = max(1.0, 2 * reads / COUNT_MREADS_PER_HOUR)
    count_gb = max(8, math.ceil(2 * (2 + 0.06 * reads) + library_bytes / 1e9 * 3))
    r = {
        "partition": "normal",
        "bcl_convert": {"cpus": 8, "mem": "64G", "time": "6:00:00"},
        "merge": {"cpus": 8, "mem": "%dG" % max(8, min(64, math.ceil(4 + 0.3 * reads))), "time": _hms(merge_h)},
        "count": {"cpus": 1, "mem": "%dG" % min(count_gb, 180), "time": _hms(count_h)},
        "summary": {"cpus": 1, "mem": "8G", "time": "0:30:00"},
    }
    # urgent + everything fits in the short queue (4h cap) -> use it for the per-sample stages
    r["_use_short"] = bool(urgent and merge_h <= 3.5 and count_h <= 3.5)
    return r


def describe(r, n_samples, depth):
    return ("  %d samples, ~%dM read pairs each -> merge: %s CPUs / %s / %s per sample;  count: %s / %s per sample" % (
        n_samples, READS_M[depth], r["merge"]["cpus"], r["merge"]["mem"], r["merge"]["time"], r["count"]["mem"], r["count"]["time"]))
