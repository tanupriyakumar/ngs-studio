"""Per-task entry points executed inside Slurm jobs.

    python -m ngsflow.worker <project.yaml> prepare
    python -m ngsflow.worker <project.yaml> check
    python -m ngsflow.worker <project.yaml> merge   <array_index>
    python -m ngsflow.worker <project.yaml> count   <array_index>
    python -m ngsflow.worker <project.yaml> summary
"""
import csv
import glob
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
from collections import Counter

from . import config as cfgmod
from . import construct
from . import samples as samplemod

revcomp = construct.revcomp


def orient_trim(seq, pattern, start, end):
    """Legacy (pre-construct) behaviour: flip if pattern absent, then trim both ends."""
    if pattern and pattern not in seq:
        seq = revcomp(seq)
    return seq[start:len(seq) - end if end else None]


def _dirs(cfg):
    w = cfg["workdir"]
    d = {k: os.path.join(w, k) for k in ("pear", "cutadapt", "counts", "qc", "check")}
    for p in d.values():
        os.makedirs(p, exist_ok=True)
    return d


def _task_sample(cfg, idx):
    rows = samplemod.read_manifest(cfg["workdir"])
    if int(idx) > len(rows):
        return None  # array was sized from the SampleSheet; this slot has no sample
    return rows[int(idx) - 1]


def prepare(cfg):
    """After bcl-convert: find the FASTQs and write the real sample list."""
    found = samplemod.discover(cfg)
    if not found:
        sys.exit("No paired FASTQs found in %s - did bcl-convert produce output?" % cfg["fastq_dir"])
    samplemod.write_manifest(cfg, found)
    print("%d samples found" % len(found))
    # checksums of every input, for run.json (done here, inside a job: the files can be large)
    import hashlib

    def sha(path):
        hsh = hashlib.sha256()
        with open(path, "rb") as fh:
            for block in iter(lambda: fh.read(1 << 22), b""):
                hsh.update(block)
        return hsh.hexdigest()
    libs = {l["path"] for a in (cfg.get("adapter_sets") or {}).values() for l in a.get("libraries") or []} | \
           {l["path"] for l in (cfg.get("count") or {}).get("libraries") or []}
    inputs = {"fastq": [{"sample": f["id"], "path": f[k], "bytes": os.path.getsize(f[k]), "sha256": sha(f[k])} for f in found for k in ("r1", "r2")],
              "libraries": [{"path": q, "bytes": os.path.getsize(q), "sha256": sha(q)} for q in sorted(libs) if os.path.exists(q)]}
    with open(os.path.join(cfg["workdir"], "inputs.json"), "w") as fh:
        json.dump(inputs, fh, indent=1)


def _with_adapters(log):
    """Reads in which cutadapt found the adapters, from its log (right whether or not untrimmed reads are kept)."""
    m = re.search(r"Reads with adapters:\s*([\d,]+)", open(log).read())
    return int(m.group(1).replace(",", "")) if m else None


def _run(cmd, log):
    print("+", " ".join(cmd), flush=True)
    with open(log, "w") as fh:
        subprocess.run(cmd, check=True, stdout=fh, stderr=subprocess.STDOUT)


def _merge_one(cfg, s, outdir, r1=None, r2=None, cpus="1"):
    """Merge (PEAR) or take R1 only, then cutadapt. Returns (cutadapt_fastq, qc dict, cutadapt_log)."""
    t = cfg.get("tools") or {}
    m = cfg.get("merge") or {}
    r1, r2 = r1 or s["r1"], r2 or s["r2"]
    qc = {"sample": s["id"]}
    if m.get("mode", "pear") == "paired":
        args, why = construct.cutadapt_paired_args(cfg)
        if args is None:
            sys.exit("merge.mode is 'paired' but " + why + ". Fill in both construct flanks.")
        o1 = os.path.join(outdir["cutadapt"], s["id"] + "_R1.fastq")
        o2 = os.path.join(outdir["cutadapt"], s["id"] + "_R2.fastq")
        log = os.path.join(outdir["cutadapt"], s["id"] + ".log")
        _run([t.get("cutadapt", "cutadapt"), "-j", cpus] + args + ["-o", o1, "-p", o2, r1, r2], log)
        txt = open(log).read()
        a = re.search(r"Total read pairs processed:\s*([\d,]+)", txt)
        b = re.search(r"Pairs written \(passing filters\):\s*([\d,]+)", txt)
        if a:
            qc["read_pairs"] = int(a.group(1).replace(",", ""))
        if b:
            qc["flank_trimmed"] = int(b.group(1).replace(",", ""))
        return (o1, o2), qc, None
    if m.get("mode", "pear") == "r1_only":
        src = r1
    else:
        prefix = os.path.join(outdir["pear"], s["id"])
        _run([t.get("pear", "pear"), "-j", cpus, "-f", r1, "-r", r2, "-o", prefix]
             + [str(a) for a in m.get("pear_args") or []], prefix + ".log")
        txt = open(prefix + ".log").read()
        mm = re.search(r"Assembled reads \.+:\s*([\d,]+)\s*/\s*([\d,]+)", txt)
        if mm:
            qc["assembled"] = int(mm.group(1).replace(",", ""))
            qc["read_pairs"] = int(mm.group(2).replace(",", ""))
        src = prefix + ".assembled.fastq"
    args, _ = construct.cutadapt_args(cfg)
    if args is None:
        sys.exit("No flanks defined: set construct.five_prime_flank / three_prime_flank in project.yaml "
                 "(run `ngsflow check` to get suggestions from your reads).")
    out_fq = os.path.join(outdir["cutadapt"], s["id"] + ".fastq")
    log = os.path.join(outdir["cutadapt"], s["id"] + ".log")
    _run([t.get("cutadapt", "cutadapt"), "-j", cpus] + args + ["-o", out_fq, src], log)
    txt = open(log).read()
    mm = re.search(r"Reads written \(passing filters\):\s*([\d,]+)", txt)
    if mm:
        qc["flank_trimmed"] = int(mm.group(1).replace(",", ""))
    found = _with_adapters(log)
    qc["adapters_found"] = found if found is not None else qc.get("flank_trimmed")
    return out_fq, qc, src


def merge(cfg, idx):
    d = _dirs(cfg)
    s = _task_sample(cfg, idx)
    if s is None:
        print("no sample for array index", idx)
        return
    cfg = construct.for_sample(cfg, s)
    out_fq, qc, src = _merge_one(cfg, s, d, cpus=os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    with open(os.path.join(d["qc"], s["id"] + ".merge.json"), "w") as fh:
        json.dump(qc, fh)
    if not (cfg.get("merge") or {}).get("keep_intermediate") and src and src.endswith(".assembled.fastq"):
        for f in glob.glob(os.path.join(d["pear"], s["id"] + ".*.fastq")):
            os.remove(f)


def _fastq_seqs(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                yield line.rstrip("\n")


def _read_prep(cfg):
    """Return fn(seq)->seq applied to cutadapt output reads before counting."""
    c = cfg["count"]
    start, end = int(c.get("trim_start") or 0), int(c.get("trim_end") or 0)
    legacy = c.get("orientation_pattern") if not (construct.get(cfg)["five"] or construct.get(cfg)["three"]) else None
    if legacy:
        return lambda s: orient_trim(s.upper(), legacy, start, end)
    return lambda s: (s.upper()[start:len(s) - end if end else None])


def _progress(iterable, total=None, desc="", unit="reads", progress_file=None):
    """Yield from iterable while showing a tqdm bar in the job log (like seqkit_to_counts_tqdm.py).
    Also writes '<done> <total> <desc>' to progress_file every few seconds, so a front end can show it.
    Falls back to plain progress lines when tqdm is not installed."""
    import time
    try:
        from tqdm import tqdm
        bar = tqdm(total=total, desc=desc, unit=" " + unit, unit_scale=True, mininterval=5, file=sys.stderr, dynamic_ncols=False, ncols=100)
    except ImportError:
        bar = None
    n, last = 0, time.time()

    def note(final=False):
        if progress_file:
            tmp = progress_file + ".tmp"
            with open(tmp, "w") as fh:
                fh.write("%d %s %s\n" % (n, total if total else (n if final else 0), desc))
            os.replace(tmp, progress_file)
        if bar is None:
            sys.stderr.write("%s: %s%s %s\n" % (desc, format(n, ","), " of " + format(total, ",") if total else "", unit))
            sys.stderr.flush()

    for item in iterable:
        yield item
        n += 1
        if bar is not None:
            bar.update(1)
        if n % 50000 == 0 and time.time() - last >= 5:
            last = time.time()
            note()
    if bar is not None:
        bar.close()
    note(final=True)


def _libname(lib):
    return lib.get("name") or re.sub(r"\.(csv|tsv|txt)(\.gz)?$", "", os.path.basename(lib["path"]))


def _load_library(lib, cfg):
    """{prepared insert sequence: design id or None} for one library spec."""
    from . import library as libmod
    seqs = {}
    legacy = cfg["count"].get("orientation_pattern") if not (construct.get(cfg)["five"] or construct.get(cfg)["three"]) else None
    for raw, lid in _progress(libmod.iter_entries(lib), desc="Loading library %s" % _libname(lib)[:40], unit="designs"):
        if legacy:
            k = orient_trim(raw.upper(), legacy, cfg["count"].get("trim_start", 0), cfg["count"].get("trim_end", 0))
        else:
            k = construct.strip_library_seq(raw, lib, cfg)
        seqs.setdefault(k, lid)
    return seqs


def count(cfg, idx):
    d = _dirs(cfg)
    s = _task_sample(cfg, idx)
    if s is None:
        print("no sample for array index", idx)
        return
    cfg = construct.for_sample(cfg, s)
    c = cfg["count"]
    libs = {_libname(l): _load_library(l, cfg) for l in c.get("libraries") or []}
    allseqs = set().union(*libs.values()) if libs else None
    # progress bar total: the number of reads cutadapt wrote for this sample (recorded by the merge step)
    expect, pfile = None, os.path.join(d["qc"], s["id"] + ".count.progress")
    mj = os.path.join(d["qc"], s["id"] + ".merge.json")
    if os.path.exists(mj):
        expect = json.load(open(mj)).get("flank_trimmed")
    bar = lambda it: _progress(it, total=expect, desc="Counting %s" % s["id"][:40], progress_file=pfile)
    ids = {}
    for lib in libs.values():
        for k, v in lib.items():
            if v and k not in ids:
                ids[k] = v
    paired = (cfg.get("merge") or {}).get("mode") == "paired"
    cnt = Counter()
    total = 0
    extra = {}
    if paired:
        k5, k3 = construct.paired_keep(cfg)
        f1 = os.path.join(d["cutadapt"], s["id"] + "_R1.fastq")
        f2 = os.path.join(d["cutadapt"], s["id"] + "_R2.fastq")
        too_short = 0
        ts, te = int(c.get("trim_start") or 0), int(c.get("trim_end") or 0)   # extra bases off the insert start (R1) / end (R2)
        for a, b in bar(zip(_fastq_seqs(f1), _fastq_seqs(f2))):
            total += 1
            key = construct.pair_key(a[ts:], b[te:], k5, k3)
            if key is None:
                too_short += 1
            else:
                cnt[key] += 1
        extra = {"pairs_too_short": too_short, "keep_5p": k5, "keep_3p": k3}
        # translate library inserts to the same key; remember which keys are ambiguous
        keymap, ambiguous = {}, set()
        for name in list(libs):
            keyed = set()
            for ins in libs[name]:
                k = construct.library_key(ins, k5, k3)
                if k is None:
                    continue
                if k in keymap and keymap[k] != ins:
                    ambiguous.add(k)
                keymap.setdefault(k, ins)
                keyed.add(k)
            libs[name] = keyed
        if libs:
            allseqs = set().union(*libs.values())
            extra["library_ambiguous_keys"] = len(ambiguous)
        fq = None
    else:
        prep = _read_prep(cfg)
        fq = os.path.join(d["cutadapt"], s["id"] + ".fastq")
        for seq in bar(_fastq_seqs(fq)):
            total += 1
            cnt[prep(seq)] += 1
    qc = {"sample": s["id"], "reads_after_cutadapt": total, "unique_seqs": len(cnt)}
    qc.update(extra)
    for name, lib in libs.items():
        hit = sum(v for k, v in cnt.items() if k in lib)
        qc["%s_reads" % name] = hit
        qc["%s_pct" % name] = round(100.0 * hit / total, 2) if total else 0.0
        qc["%s_unique_seen" % name] = sum(1 for k in cnt if k in lib)
        qc["%s_size" % name] = len(lib)
    min_count = int(c.get("min_count", 1 if libs else 2))
    with open(os.path.join(d["counts"], s["id"] + ".csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["dna-seq", "count"] + (["library_id"] if libs else []))
        for k, v in cnt.most_common():
            if v < min_count:
                break
            if allseqs is None or k in allseqs:
                # paired + library: report the full designed insert (unless two designs share the key)
                seq_out = keymap[k] if paired and libs and k not in ambiguous else k
                w.writerow([seq_out, v] + ([ids.get(seq_out, "")] if libs else []))
    with open(os.path.join(d["qc"], s["id"] + ".count.json"), "w") as fh:
        json.dump(qc, fh)
    print(json.dumps(qc, indent=1))
    if not paired and libs:        # read lengths and what the unmatched reads are (for the result reports)
        try:
            from . import reports
            with open(os.path.join(d["qc"], s["id"] + ".detail.json"), "w") as fh:
                json.dump(reports.sample_detail(cnt, libs), fh)
        except ImportError as e:   # numpy missing: the counts are still complete
            print("detail report skipped:", e)
    if not (cfg.get("merge") or {}).get("keep_intermediate"):
        for f in ([fq] if fq else [f1, f2]):
            os.remove(f)


# ---------------------------------------------------------------- check (sanity gate)
def _subsample(src, dst, n):
    op = gzip.open if src.endswith(".gz") else open
    with op(src, "rt") as fi, open(dst, "w") as fo:
        for i, line in enumerate(fi):
            if i >= 4 * n:
                break
            fo.write(line)


def _pick(rows, k):
    if len(rows) <= k:
        return rows
    return [rows[i * (len(rows) - 1) // (k - 1)] for i in range(k)]


def _check_sample(cfg, s, d, n, cpus, libs_cache):
    """Check one sample with its own adapter set. Returns (result dict, [problems])."""
    mode = (cfg.get("merge") or {}).get("mode", "pear")
    tools = cfg.get("tools") or {}
    have_flanks = construct.flanks_ok(cfg)
    setname = construct.describe_set({"five_prime_flank": construct.get(cfg)["five"], "three_prime_flank": construct.get(cfg)["three"],
                                      "libraries": (cfg.get("count") or {}).get("libraries")})
    if setname not in libs_cache:
        libs_cache[setname] = {_libname(l): _load_library(l, cfg) for l in (cfg["count"].get("libraries") or [])}
    libs = libs_cache[setname]
    prep = _read_prep(cfg)
    r1, r2 = os.path.join(d["check"], s["id"] + "_R1.fastq"), os.path.join(d["check"], s["id"] + "_R2.fastq")
    _subsample(s["r1"], r1, n)
    _subsample(s["r2"], r2, n)
    res = {"sample": s["id"], "adapter_set": setname, "mode": mode}
    if mode == "paired":
        r1s, r2s = list(_fastq_seqs(r1)), list(_fastq_seqs(r2))
        res["reads_examined"] = len(r1s)
        res["suggested_5p_flank"] = construct.discover_flank(r1s, "start")
        sug3 = construct.discover_flank(r2s, "start")       # R2 starts with revcomp(3' flank)
        if sug3:
            sug3["sequence"] = revcomp(sug3["sequence"])
        res["suggested_3p_flank"] = sug3
        if have_flanks:
            args, _ = construct.cutadapt_paired_args(cfg)
            o1, o2 = os.path.join(d["check"], s["id"] + ".t1.fastq"), os.path.join(d["check"], s["id"] + ".t2.fastq")
            _run([tools.get("cutadapt", "cutadapt"), "-j", cpus] + args + ["-o", o1, "-p", o2, r1, r2],
                 os.path.join(d["check"], s["id"] + ".cutadapt.log"))
            t1, t2 = list(_fastq_seqs(o1)), list(_fastq_seqs(o2))
            res["flank_found_pct"] = round(100.0 * len(t1) / max(1, len(r1s)), 1)
            if t1:
                l1, l2 = sorted(len(x) for x in t1), sorted(len(x) for x in t2)
                p5 = lambda L: L[int(0.05 * (len(L) - 1))]
                res["insert_bases_in_R1 (5th pct/median)"] = "%d / %d" % (p5(l1), l1[len(l1) // 2])
                res["insert_bases_in_R2 (5th pct/median)"] = "%d / %d" % (p5(l2), l2[len(l2) // 2])
                res["suggested keep_5p / keep_3p"] = "%d / %d" % (p5(l1), p5(l2))
                k5, k3 = construct.paired_keep(cfg)
                cc = cfg.get("count") or {}
                ts, te = int(cc.get("trim_start") or 0), int(cc.get("trim_end") or 0)
                keys = [construct.pair_key(x[ts:], y[te:], k5, k3) for x, y in zip(t1, t2)]
                res["pairs_long_enough_pct"] = round(100.0 * sum(k is not None for k in keys) / len(keys), 1)
                for name, lib in libs.items():
                    lk = {construct.library_key(x, k5, k3) for x in lib}
                    res["%s_match_pct" % name] = round(100.0 * sum(1 for k in keys if k in lk) / len(keys), 1)
    else:
        if mode == "pear":
            prefix = os.path.join(d["check"], s["id"])
            _run([tools.get("pear", "pear"), "-j", cpus, "-f", r1, "-r", r2, "-o", prefix]
                 + [str(a) for a in (cfg.get("merge") or {}).get("pear_args") or []], prefix + ".log")
            mm = re.search(r"Assembled reads \.+:\s*([\d,]+)\s*/\s*([\d,]+)", open(prefix + ".log").read())
            res["merge_pct"] = round(100.0 * int(mm.group(1).replace(",", "")) / max(1, int(mm.group(2).replace(",", ""))), 1) if mm else None
            reads_fq = prefix + ".assembled.fastq"
        else:
            reads_fq = r1
        seqs = list(_fastq_seqs(reads_fq)) if os.path.exists(reads_fq) else []
        res["reads_examined"] = len(seqs)
        res["suggested_5p_flank"] = construct.discover_flank(seqs, "start")
        # with R1 only the read usually ends inside the variable region, so its "end" is not a flank
        res["suggested_3p_flank"] = construct.discover_flank(seqs, "end") if mode == "pear" else "n/a (R1 only: reads don't reach the 3' flank)"
        if have_flanks and seqs:
            args, _ = construct.cutadapt_args(cfg)
            out = os.path.join(d["check"], s["id"] + ".trimmed.fastq")
            clog = os.path.join(d["check"], s["id"] + ".cutadapt.log")
            _run([tools.get("cutadapt", "cutadapt"), "-j", cpus] + args + ["-o", out, reads_fq], clog)
            trimmed = list(_fastq_seqs(out))
            found = _with_adapters(clog)             # not len(trimmed): untrimmed reads may be kept in the output
            res["flank_found_pct"] = round(100.0 * (found if found is not None else len(trimmed)) / len(seqs), 1)
            if libs and trimmed:
                for name, lib in libs.items():
                    res["%s_match_pct" % name] = round(100.0 * sum(1 for t in trimmed if prep(t) in lib) / len(trimmed), 1)
    # verdict for this sample
    ck = cfg.get("check") or {}
    mins = {"merge": float(ck.get("min_merge_pct", 50)), "flank": float(ck.get("min_flank_pct", 50)), "lib": float(ck.get("min_library_pct", 20))}
    probs, sid = [], "%s [%s]" % (s["id"], setname)
    if mode == "pear" and res.get("merge_pct") is not None and res["merge_pct"] < mins["merge"]:
        probs.append("%s: only %.0f%% of read pairs merge. R1 and R2 probably don't overlap; use mode 'paired' for this adapter set "
                     "(counts each pair by the start and end of the insert)." % (sid, res["merge_pct"]))
    if have_flanks and res.get("flank_found_pct") is not None and res["flank_found_pct"] < mins["flank"]:
        probs.append("%s: the flanks were found in only %.0f%% of reads. Compare with the suggested flanks." % (sid, res["flank_found_pct"]))
    if res.get("pairs_long_enough_pct") is not None and res["pairs_long_enough_pct"] < 50:
        probs.append("%s: only %.0f%% of pairs have enough insert bases for keep_5p/keep_3p = %s/%s (suggested: %s)."
                     % ((sid, res["pairs_long_enough_pct"]) + construct.paired_keep(cfg) + (res.get("suggested keep_5p / keep_3p"),)))
    tot = sum(v for k, v in res.items() if k.endswith("_match_pct"))
    if libs and have_flanks and "flank_found_pct" in res and tot < mins["lib"]:
        probs.append("%s: only %.0f%% of flank-trimmed reads match the reference library. Wrong library, or its sequences carry "
                     "different flanks." % (sid, tot))
    return res, probs, have_flanks


def check(cfg):
    """Test a small read sample from each adapter set: merge rate, flank hit rate, library match; suggest flanks."""
    d = _dirs(cfg)
    n = int((cfg.get("check") or {}).get("reads", 20000))
    rows = samplemod.read_manifest(cfg["workdir"])
    cpus = os.environ.get("SLURM_CPUS_PER_TASK", "1")
    groups = {}
    for r in rows:
        groups.setdefault(r.get("adapters") or "", []).append(r)
    per = 3 if len(groups) == 1 else 2
    results, problems, missing, cache = [], [], [], {}
    for setname, members in groups.items():
        for s in _pick(members, per):
            res, probs, ok = _check_sample(construct.for_sample(cfg, s), s, d, n, cpus, cache)
            results.append(res)
            problems += probs
            if not ok:
                missing.append(res["adapter_set"])
    report = {"verdict": "fail" if problems else ("suggest" if missing else "pass"), "problems": problems, "samples": results}
    with open(os.path.join(d["check"], "check.json"), "w") as fh:
        json.dump(report, fh, indent=1)
    lines = ["ngsflow check (%d reads per sample)" % n, ""]
    for r in results:
        lines.append("sample %s" % r["sample"])
        for k, v in r.items():
            if k != "sample":
                lines.append("   %s: %s" % (k, v))
    lines.append("")
    if problems:
        lines += ["PROBLEMS:"] + ["  - " + p for p in problems]
    if missing:
        lines.append("No usable flanks yet for: %s. Use the suggested flanks above to fill them in, then run again."
                     % ", ".join(sorted(set(missing))))
    if not problems and not missing:
        lines.append("Looks good - safe to run the full job.")
    txt = "\n".join(lines)
    open(os.path.join(d["check"], "check.txt"), "w").write(txt + "\n")
    print(txt)
    if problems:
        sys.exit(1)   # non-zero exit => dependent merge/count jobs never start


# ---------------------------------------------------------------- summary
def _friendly(names, sid):
    """Look up a friendly name by FASTQ-derived id, then by SampleSheet id (strip _S<n>[_L00x])."""
    if sid in names:
        return names[sid]
    base = re.sub(r"_S\d+(_L\d{3})?$", "", sid)
    return names.get(base, sid)


def _names(cfg):
    names = dict(cfg.get("rename") or {})
    if cfg.get("rename_csv"):
        with open(cfg["rename_csv"], newline="") as fh:
            for row in csv.reader(fh):
                if len(row) >= 2 and row[0] != "sample":
                    names[row[0]] = row[1]
    return names


def summary(cfg):
    d = _dirs(cfg)
    rows = samplemod.read_manifest(cfg["workdir"])
    names = _names(cfg)
    qcs, mat, samples, variant_ids = [], {}, [], {}
    for s in rows:
        q = {}
        for part in ("merge", "count"):
            p = os.path.join(d["qc"], "%s.%s.json" % (s["id"], part))
            if os.path.exists(p):
                q.update(json.load(open(p)))
        q["name"] = _friendly(names, s["id"])
        qcs.append(q)
        samples.append(q["name"])
        cf = os.path.join(d["counts"], s["id"] + ".csv")
        if os.path.exists(cf):
            with open(cf, newline="") as fh:
                rd = csv.reader(fh)
                next(rd, None)
                for row in rd:
                    mat.setdefault(row[0], {})[q["name"]] = int(row[1])
                    if len(row) > 2 and row[2]:
                        variant_ids[row[0]] = row[2]
    cols = sorted({k for q in qcs for k in q}, key=lambda k: (k not in ("sample", "name"), k))
    with open(os.path.join(cfg["workdir"], "qc_summary.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(qcs)
    with open(os.path.join(cfg["workdir"], "count_matrix.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["dna-seq"] + samples)
        for k in sorted(mat):
            w.writerow([k] + [mat[k].get(n, 0) for n in samples])
    if variant_ids:
        with open(os.path.join(cfg["workdir"], "variant_ids.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["dna-seq", "library_id"])
            for k in sorted(variant_ids):
                w.writerow([k, variant_ids[k]])
    ren = os.path.join(cfg["workdir"], "renamed_counts")
    os.makedirs(ren, exist_ok=True)
    for s, q in zip(rows, qcs):
        src = os.path.join(d["counts"], s["id"] + ".csv")
        if os.path.exists(src):
            shutil.copy(src, os.path.join(ren, q["name"] + ".csv"))
    try:
        from . import report
        report.build(cfg["workdir"], cfg)
    except Exception as e:  # the report is a convenience; never fail the run over it
        print("report skipped:", e)
    print("wrote qc_summary.tsv, count_matrix.csv, renamed_counts/, report.html in", cfg["workdir"])


def enrich(cfg, spec_path):
    """log2 enrichment (reads-per-million) of selected samples over an input sample. Runs as a Slurm job."""
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    spec = json.load(open(spec_path))
    w = cfg["workdir"]
    inp, sel, mi, tag = spec["input"], spec["selected"], int(spec.get("min_input", 5)), spec["tag"]
    cm = pd.read_csv(os.path.join(w, "count_matrix.csv"), index_col=0, usecols=lambda c: c in ["dna-seq", inp] + sel)
    cpm = cm / cm.sum(axis=0) * 1e6
    keep = cm[inp] >= mi
    enr = np.log2((cpm.loc[keep, sel] + 1.0) / (cpm.loc[keep, [inp]].values + 1.0))
    enr["mean"] = enr.mean(axis=1)
    enr["input_reads"] = cm.loc[keep, inp]
    idf = os.path.join(w, "variant_ids.csv")
    if os.path.exists(idf):
        ids = pd.read_csv(idf, index_col=0)["library_id"]
        enr.insert(0, "design", ids.reindex(enr.index))
    enr = enr.sort_values("mean", ascending=False)
    d = os.path.join(w, "enrichment")
    enr.to_csv(os.path.join(d, tag + ".csv"))
    enr.head(100).to_csv(os.path.join(d, tag + "_top100.csv"))
    fig, ax = plt.subplots(figsize=(max(5, 0.6 * len(sel) + 2), 3.8))
    enr[sel].plot.box(ax=ax, rot=90, showfliers=False)
    ax.axhline(0, color="#999", lw=0.8)
    ax.set_ylabel("log2 enrichment vs %s" % inp)
    ax.set_title("%d variants with >= %d input reads" % (len(enr), mi), fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(d, tag + ".png"), dpi=110)
    print("wrote", os.path.join(d, tag + ".csv"), len(enr), "variants")


def main(argv=None):
    from . import guard
    guard.require_compute_node()          # never compute on a login node
    a = argv or sys.argv[1:]
    cfg = cfgmod.load(a[0])
    stage = a[1]
    if stage == "enrich":
        return enrich(cfg, a[2])
    if stage == "reports":
        from . import reports
        return reports.build(cfg)
    if stage in ("summary", "prepare", "check"):
        {"summary": summary, "prepare": prepare, "check": check}[stage](cfg)
    else:
        {"merge": merge, "count": count}[stage](cfg, a[2])


if __name__ == "__main__":
    main()
