"""Discover samples from FASTQ names (<sample>_S<n>_[L00x_]R1_001.fastq.gz)."""
import glob
import os
import re

R1_RE = re.compile(r"^(?P<sample>.+?)(?:_(?P<lane>L\d{3}))?_R1_001\.fastq(?:\.gz)?$")


def from_csv(path):
    """Explicit file list (samples.csv): sample_id, r1, r2, adapters (+ name/group/role, ignored here)."""
    import csv
    out = []
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            if row.get("sample_id") and row.get("r1") and row.get("r2"):
                out.append({"id": row["sample_id"], "r1": row["r1"], "r2": row["r2"], "adapters": (row.get("adapters") or "").strip()})
    return out


def discover(cfg):
    if cfg.get("samples_csv") and os.path.exists(cfg["samples_csv"]):
        return from_csv(cfg["samples_csv"])
    out = []
    lane = cfg.get("lane")
    excl = cfg.get("exclude_samples") or []
    pat = re.compile(cfg["sample_pattern"]) if cfg.get("sample_pattern") else None   # e.g. "^Sample_" to pick one group
    for r1 in sorted(glob.glob(os.path.join(cfg["fastq_dir"], "*_R1_001.fastq*"))):
        m = R1_RE.match(os.path.basename(r1))
        if not m or any(m["sample"].startswith(e) for e in excl):
            continue
        if pat and not pat.search(m["sample"]):
            continue
        if lane and m["lane"] != lane:
            continue
        r2 = r1.replace("_R1_001", "_R2_001")
        if not os.path.exists(r2):
            continue
        key = m["sample"] + ("_" + m["lane"] if m["lane"] else "")
        out.append({"id": key, "r1": r1, "r2": r2})
    return out


def write_manifest(cfg, samples):
    os.makedirs(cfg["workdir"], exist_ok=True)
    p = os.path.join(cfg["workdir"], "samples.tsv")
    with open(p, "w") as fh:
        fh.write("id\tr1\tr2\tadapters\n")
        for s in samples:
            fh.write("%s\t%s\t%s\t%s\n" % (s["id"], s["r1"], s["r2"], s.get("adapters", "")))
    return p


def read_manifest(workdir):
    rows = []
    with open(os.path.join(workdir, "samples.tsv")) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows.append({"id": f[0], "r1": f[1], "r2": f[2], "adapters": f[3] if len(f) > 3 else ""})
    return rows
