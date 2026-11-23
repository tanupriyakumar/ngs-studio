"""Construct (flank) helpers shared by the worker, checks and wizard.

A cDNA display construct is  [5' flank][variable region][3' flank].  Every project defines its own
flanks in project.yaml under `construct:`; nothing is hardcoded to one assay.
"""
import re
from collections import Counter

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
DNA = re.compile(r"^[ACGTNacgtn]*$")


def revcomp(s):
    return s.translate(_COMP)[::-1]


def get(cfg):
    c = cfg.get("construct") or {}
    return {
        "five": (c.get("five_prime_flank") or "").strip().upper(),
        "three": (c.get("three_prime_flank") or "").strip().upper(),
        "error_rate": float(c.get("error_rate", 0.1)),
        "discard_untrimmed": bool(c.get("discard_untrimmed", True)),
        "min_overlap": int(c["min_overlap"]) if c.get("min_overlap") not in (None, "") else None,
        "either_orientation": bool(c.get("either_orientation", False)),
    }


def cutadapt_args(cfg):
    """Build the cutadapt flank arguments. Returns (args, description) or (None, reason)."""
    legacy = (cfg.get("merge") or {}).get("cutadapt_adapter")
    c = get(cfg)
    if not c["five"] and not c["three"]:
        if legacy:   # backwards compatible with older configs
            return ["-g", legacy] + [str(a) for a in (cfg["merge"].get("cutadapt_args") or [])], legacy
        return None, "no flanks defined"
    f5, f3 = c["five"], c["three"]
    if f5 and f3:
        adapter, flag = f5 + "..." + f3, "-g"
        minov = min(len(f5), len(f3))
    elif f5:
        adapter, flag, minov = f5, "-g", len(f5)
    else:
        adapter, flag, minov = f3, "-a", len(f3)
    args = [flag, adapter, "-e", str(c["error_rate"]), "-O", str(c["min_overlap"] or max(3, minov - 2))]
    if c["discard_untrimmed"]:
        args.append("--discard-untrimmed")
    if c["either_orientation"]:
        args.append("--revcomp")
    return args + [str(a) for a in (cfg.get("merge") or {}).get("cutadapt_extra_args", [])], adapter


def strip_library_seq(seq, lib, cfg):
    """Reduce a reference library sequence to the region that is compared with the reads.

    The library region is set per library, independently of the cutadapt adapters:
      strip_5p / strip_3p : remove everything up to and including / from these sequences
      trim_start / trim_end: remove a fixed number of bases
      neither              : remove the cutadapt adapters (default)"""
    s = seq.strip().upper()
    c = get(cfg)
    if "strip_5p" in lib or "strip_3p" in lib:
        f5, f3 = (lib.get("strip_5p") or "").upper(), (lib.get("strip_3p") or "").upper()
    elif lib.get("trim_start") is not None or lib.get("trim_end") is not None:
        # fixed number of bases; first put reverse-complement designs the right way round (using the adapters)
        f5, f3 = c["five"], c["three"]
        if (f5 or f3) and not ((f5 and f5 in s) or (f3 and f3 in s)):
            rc = revcomp(s)
            if (f5 and f5 in rc) or (f3 and f3 in rc):
                s = rc
        a, b = int(lib.get("trim_start") or 0), int(lib.get("trim_end") or 0)
        return s[a:len(s) - b if b else None]
    else:
        f5, f3 = c["five"], c["three"]
    # some library files store a design in reverse complement: flip it if that's where the flanks are
    if (f5 or f3) and not ((f5 and f5 in s) or (f3 and f3 in s)):
        rc = revcomp(s)
        if (f5 and f5 in rc) or (f3 and f3 in rc):
            s = rc
    if f5 and f5 in s:
        s = s.split(f5, 1)[1]
    if f3 and f3 in s:
        s = s.rsplit(f3, 1)[0]
    return s


def discover_flank(seqs, side, k=14, region=60, min_frac=0.2, ext_frac=0.85, max_len=60):
    """Suggest the constant flank at the read start ('start') or end ('end') from a read sample.

    Finds the most common k-mer near the end of the read, then extends it in both directions while
    >= ext_frac of reads agree on the next base. Heuristic: confirm it against your design.
    """
    if side == "end":
        seqs = [revcomp(s) for s in seqs]
    seqs = [s for s in seqs if len(s) >= k]
    if not seqs:
        return None
    cnt = Counter()
    for s in seqs:
        reg = s[:region + k]
        cnt.update({reg[i:i + k] for i in range(len(reg) - k + 1)})
    best, n = cnt.most_common(1)[0]
    if n < min_frac * len(seqs):
        return None
    aligned = [(s, s.index(best)) for s in seqs if best in s[:region + k]]
    seq, right, left = best, len(best), 0
    while len(seq) < max_len:
        nxt = Counter(s[p + right] for s, p in aligned if p + right < len(s))
        if not nxt:
            break
        b, c = nxt.most_common(1)[0]
        if c / len(aligned) < ext_frac:
            break
        seq += b
        right += 1
    while len(seq) < max_len:
        prv = Counter(s[p - left - 1] for s, p in aligned if p - left - 1 >= 0)
        if not prv:
            break
        b, c = prv.most_common(1)[0]
        if c / len(aligned) < ext_frac:
            break
        seq = b + seq
        left += 1
    if side == "end":
        seq = revcomp(seq)
    return {"sequence": seq, "reads_with_it_pct": round(100.0 * n / len(seqs), 1)}


# ---------------------------------------------------------------- paired, non-overlapping reads
def paired_keep(cfg):
    p = (cfg.get("merge") or {}).get("paired") or {}
    return int(p.get("keep_5p") or 80), int(p.get("keep_3p") or 80)


def cutadapt_paired_args(cfg):
    """R1 must contain the 5' flank, R2 the reverse complement of the 3' flank; both are cut off
    (with everything before them). A pair is kept only if BOTH flanks are found."""
    c = get(cfg)
    if not (c["five"] and c["three"]):
        return None, "paired mode needs both a 5' and a 3' flank"
    f5, rc3 = c["five"], revcomp(c["three"])
    args = ["-g", f5, "-G", rc3, "-e", str(c["error_rate"]), "-O", str(c["min_overlap"] or max(3, min(len(f5), len(rc3)) - 2)),
            "--discard-untrimmed", "--pair-filter=any"]
    return args + [str(a) for a in (cfg.get("merge") or {}).get("cutadapt_extra_args", [])], f5 + " / " + rc3


def pair_key(r1_insert, r2_insert, k5, k3):
    """Variant key for a read pair: first k5 bases of the insert (R1) | last k3 bases (from R2).
    Returns None when either read is too short after flank removal."""
    if len(r1_insert) < k5 or len(r2_insert) < k3:
        return None
    return r1_insert[:k5].upper() + "|" + revcomp(r2_insert[:k3].upper())


def library_key(insert, k5, k3):
    return insert[:k5] + "|" + insert[-k3:] if len(insert) >= max(k5, k3) else None


# ---------------------------------------------------------------- named adapter sets
def for_sample(cfg, sample):
    """Return a config view whose construct/merge/count reflect the sample's adapter set.
    Samples without a set use the project-wide `construct:` block."""
    name = (sample or {}).get("adapters") or ""
    if not name:
        return cfg
    sets = cfg.get("adapter_sets") or {}
    if name not in sets:
        raise KeyError("sample %s uses adapter set '%s', which is not defined" % (sample["id"], name))
    a = sets[name]
    v = dict(cfg)
    v["construct"] = {"five_prime_flank": a.get("five_prime_flank", ""), "three_prime_flank": a.get("three_prime_flank", ""),
                      "either_orientation": a.get("either_orientation", False), "error_rate": a.get("error_rate", 0.1),
                      "discard_untrimmed": a.get("discard_untrimmed", True), "min_overlap": a.get("min_overlap")}
    v["merge"] = dict(cfg.get("merge") or {}, mode=a.get("mode", "pear"),
                      paired={"keep_5p": a.get("keep_5p"), "keep_3p": a.get("keep_3p")},
                      cutadapt_extra_args=a.get("cutadapt_extra_args", []))
    v["merge"].pop("cutadapt_adapter", None)
    v["count"] = dict(cfg.get("count") or {}, libraries=a.get("libraries") or [],
                      trim_start=int(a.get("read_trim_start") or 0), trim_end=int(a.get("read_trim_end") or 0))
    v["count"].pop("orientation_pattern", None)
    return v


def flanks_ok(cfg):
    paired = (cfg.get("merge") or {}).get("mode") == "paired"
    return (cutadapt_paired_args(cfg) if paired else cutadapt_args(cfg))[0] is not None


def missing_flanks(cfg, samples):
    """Sample ids whose (adapter-set or project) construct can't be trimmed yet."""
    return [s["id"] for s in samples if not flanks_ok(for_sample(cfg, s))]


def describe_set(a, short=10):
    """'5′ TCGGCTTCGC… · 3′ CACGAGGGTG… · library.csv' - how adapter sets are shown to people (they have no names)."""
    import os
    cut = lambda x: (x[:short] + "…") if x and len(x) > short else (x or "—")
    libs = ", ".join(os.path.basename(l["path"]) for l in a.get("libraries") or []) or "no library"
    text = "5′ %s · 3′ %s · %s" % (cut(a.get("five_prime_flank")), cut(a.get("three_prime_flank")), libs)
    return ("%s · %s" % (a["label"], text)) if a.get("label") else text
