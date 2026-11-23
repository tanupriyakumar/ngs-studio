"""Load and validate project.yaml."""
import os
import yaml

TEMPLATE = """\
# ngsflow project config. Paths may be absolute or relative to this file.
project: my_run

slurm:
  account: ""            # REQUIRED - no default on purpose. Set the allocation you want to charge.
  partition: normal
  # per-stage resources (override any of: cpus, mem, time, partition)
  bcl_convert: {cpus: 8,  mem: 64G, time: "4:00:00"}
  merge:       {cpus: 8,  mem: 8G,  time: "2:00:00"}   # PEAR + cutadapt, one array task per sample
  count:       {cpus: 1,  mem: 40G, time: "3:00:00"}   # one array task per sample
  summary:     {cpus: 1,  mem: 4G,  time: "0:20:00"}

tools:
  bcl_convert: /software/bcl-convert/4.3.6/usr/bin/bcl-convert
  pear: pear
  cutadapt: cutadapt
  # optional shell lines run at the top of every job, e.g. module load / conda activate
  env_setup: []

# Stage 1 (optional). Omit this whole block if you already have FASTQs.
bcl_convert:
  run_dir: /path/to/261105_VH01990_93_XXXX
  sample_sheet: /path/to/SampleSheet.csv
  extra_args: ["--create-fastq-for-index-reads", "true", "--bcl-num-parallel-tiles", "1"]

fastq_dir: fastq          # where FASTQs live (bcl-convert writes here)
lane: null                # e.g. L008 to restrict to one lane; null = any
exclude_samples: ["Undetermined"]

merge:
  pear_args: []           # extra PEAR args
  # cutadapt: -g 5'adapter...3'adapter style linked adapter, as in your slurm.sh
  cutadapt_adapter: "TCGGCTTCGCATAcG...CaCGAGGGTGGAGGT"
  cutadapt_args: ["-e", "0.20"]   # add "--discard-untrimmed" if you want it
  keep_intermediate: false

count:
  # sequences are reverse-complemented if orientation_pattern is absent, then trimmed
  orientation_pattern: "GGGTCGGCTTCGCATACG"
  trim_start: 18
  trim_end: 18
  libraries:                       # reference libraries; only reads exactly matching are kept
    - name: lib1
      path: /path/to/library1.csv
      seq_col: 1                   # 0-based column holding the DNA sequence
      header: false

# Optional: sample -> friendly name. Either inline or a 2-column CSV (sample,name).
rename: {}
# rename_csv: names.csv
"""


class ConfigError(Exception):
    pass


def _abs(base, p):
    if p is None:
        return None
    p = os.path.expanduser(str(p))
    return p if os.path.isabs(p) else os.path.normpath(os.path.join(base, p))


def load(path):
    path = os.path.abspath(path)
    base = os.path.dirname(path)
    with open(path) as fh:
        cfg = yaml.safe_load(fh) or {}
    cfg["_path"] = path
    cfg["_base"] = base

    acct = str((cfg.get("slurm") or {}).get("account") or "").strip()
    if not acct:
        raise ConfigError("slurm.account is required (no default). Set it in %s" % path)
    if acct == "a9009":
        raise ConfigError("slurm.account a9009 is not allowed")

    cfg["fastq_dir"] = _abs(base, cfg.get("fastq_dir", "fastq"))
    if cfg.get("bcl_convert"):
        b = cfg["bcl_convert"]
        for k in ("run_dir", "sample_sheet"):
            if not b.get(k):
                raise ConfigError("bcl_convert.%s is required" % k)
            b[k] = _abs(base, b[k])
    for k in ("merge", "count"):
        cfg[k] = cfg.get(k) or {}
    from . import construct
    c = cfg.get("construct") or {}
    for k in ("five_prime_flank", "three_prime_flank"):
        v = str(c.get(k) or "")
        if v and not construct.DNA.match(v.strip()):
            raise ConfigError("construct.%s must contain only A, C, G, T, N (got '%s')" % (k, v))
    for lib in cfg["count"].get("libraries") or []:
        lib["path"] = _abs(base, lib["path"])
    if cfg.get("samples_csv"):
        cfg["samples_csv"] = _abs(base, cfg["samples_csv"])
    for name, a in (cfg.get("adapter_sets") or {}).items():
        for k in ("five_prime_flank", "three_prime_flank"):
            v = str(a.get(k) or "")
            if v and not construct.DNA.match(v.strip()):
                raise ConfigError("adapter set '%s': %s must contain only A, C, G, T, N (got '%s')" % (name, k, v))
        if a.get("mode", "pear") not in ("pear", "paired", "r1_only"):
            raise ConfigError("adapter set '%s': mode must be pear, paired or r1_only" % name)
        for lib in a.get("libraries") or []:
            lib["path"] = _abs(base, lib["path"])
    if cfg.get("rename_csv"):
        cfg["rename_csv"] = _abs(base, cfg["rename_csv"])
    cfg["workdir"] = os.path.join(base, "ngsflow_out")
    return cfg
