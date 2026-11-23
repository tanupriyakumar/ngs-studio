"""Result reports (PRD Phase 4). Everything here runs inside Slurm jobs.

sample_detail()  is called by the count step: read lengths and what the unmatched reads are.
build()          is the final `reports` step: tables, plots, run report, methods paragraph, run.json.

Wording follows the project owner: library entries are "sequences".
  percent matching  = reads that match a library sequence / all reads after PEAR and cutadapt
  library coverage  = library sequences seen at least once / sequences in the library
Reading frame: the first base of a read after adapter trimming is codon position 1.
"""
import base64
import csv
import json
import os
import re
import subprocess
import time
from collections import Counter

from . import construct
from . import library as libmod

PALETTE = ["#219EBC", "#FB8500", "#FFB703", "#8ECAE6", "#023047", "#F28B82"]      # the GUI's colours
NAVY, AMBER, ORANGE = "#023047", "#FFB703", "#FB8500"
CATEGORIES = [("synonymous", "Synonymous (same protein as a library sequence)"),
              ("amino_acid_change", "Amino acid change"),
              ("premature_stop", "Premature stop codon"),
              ("not_multiple_of_three", "Length not a multiple of three"),
              ("other", "Other")]
_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: _AAS[16 * i + 4 * j + k] for i, a in enumerate(_BASES) for j, b in enumerate(_BASES) for k, c in enumerate(_BASES)}


def translate_many(seqs):
    """Translate many DNA strings (frame 1, whole codons only). Vectorised by length; codons with N give X."""
    import numpy as np
    base = np.full(256, 4, np.uint8)
    for i, ch in enumerate("ACGT"):
        base[ord(ch)] = base[ord(ch.lower())] = i
    aa = np.full(125, ord("X"), np.uint8)
    for i, a in enumerate("ACGT"):
        for j, b in enumerate("ACGT"):
            for k, c in enumerate("ACGT"):
                aa[25 * i + 5 * j + k] = ord(CODON[a + b + c])
    out = [""] * len(seqs)
    bylen = {}
    for i, s in enumerate(seqs):
        bylen.setdefault(len(s) // 3, []).append(i)
    for n3, idx in bylen.items():
        if n3 == 0:
            continue
        for c0 in range(0, len(idx), 100000):
            chunk = idx[c0:c0 + 100000]
            arr = np.frombuffer("".join(seqs[i][:n3 * 3] for i in chunk).encode("ascii", "replace"), np.uint8).reshape(len(chunk), n3, 3)
            code = base[arr].astype(np.uint16)
            prot = aa[code[:, :, 0] * 25 + code[:, :, 1] * 5 + code[:, :, 2]].tobytes().decode("ascii")
            for j, i in enumerate(chunk):
                out[i] = prot[j * n3:(j + 1) * n3]
    return out


def classify(seq, protein, lib_proteins, lib_lengths):
    """Exactly one category for an unmatched read (order matters; see PRD report 4)."""
    if len(seq) == 0 or len(seq) % 3:
        return "not_multiple_of_three"
    if protein in lib_proteins:
        return "synonymous"
    if "*" in protein:
        return "premature_stop"
    if len(protein) in lib_lengths:
        return "amino_acid_change"
    return "other"


def sample_detail(cnt, libs, top_n=200):
    """cnt: Counter {sequence: reads} after trimming. libs: {file name: {library sequence: id}}.
    Returns lengths of matched/unmatched reads and the make-up of the unmatched reads (by reads and by unique sequences)."""
    lib_seqs = {}
    for d in libs.values():
        for s, i in d.items():
            lib_seqs.setdefault(s, i)
    in_frame = [s for s in lib_seqs if s and len(s) % 3 == 0]
    lib_proteins = {}
    for s, p in zip(in_frame, translate_many(in_frame)):
        lib_proteins.setdefault(p, lib_seqs[s] or s)
    lib_lengths = {len(p) for p in lib_proteins}
    len_m, len_u = Counter(), Counter()
    unmatched = []
    for s, c in cnt.items():
        if s in lib_seqs:
            len_m[len(s)] += c
        else:
            len_u[len(s)] += c
            unmatched.append((s, c))
    frames = [s for s, _ in unmatched if s and len(s) % 3 == 0]
    prot = dict(zip(frames, translate_many(frames)))
    reads, unique = Counter(), Counter()
    for s, c in unmatched:
        cat = classify(s, prot.get(s, ""), lib_proteins, lib_lengths)
        reads[cat] += c
        unique[cat] += 1
    top = []
    for s, c in sorted(unmatched, key=lambda x: (-x[1], x[0]))[:top_n]:
        p = prot.get(s, "")
        cat = classify(s, p, lib_proteins, lib_lengths)
        top.append({"count": c, "dna": s, "protein": p, "category": cat, "library_id": lib_proteins.get(p, "") if cat == "synonymous" else ""})
    return {"len_matched": {str(k): v for k, v in sorted(len_m.items())}, "len_unmatched": {str(k): v for k, v in sorted(len_u.items())},
            "unmatched_reads": sum(c for _, c in unmatched), "unmatched_unique": len(unmatched),
            "by_reads": {k: reads.get(k, 0) for k, _ in CATEGORIES}, "by_unique": {k: unique.get(k, 0) for k, _ in CATEGORIES}, "top": top}


# ---------------------------------------------------------------- gather
def _pct(a, b):
    return round(100.0 * a / b, 2) if b else 0.0


def _libname(lib):
    return lib.get("name") or re.sub(r"\.(csv|tsv|txt)(\.gz)?$", "", os.path.basename(lib["path"]))


def gather(cfg):
    """One record per sample, in plotting order (groups kept together, in order of first appearance)."""
    from . import samples as samplemod
    w = cfg["workdir"]
    rows = samplemod.read_manifest(w)
    names = dict(cfg.get("rename") or {})
    groups = {}
    if cfg.get("samples_csv") and os.path.exists(cfg["samples_csv"]):
        with open(cfg["samples_csv"], newline="") as fh:
            for r in csv.DictReader(fh):
                groups[r["sample_id"]] = (r.get("group") or "").strip()
                if r.get("name"):
                    names.setdefault(r["sample_id"], r["name"])
    out = []
    for r in rows:
        view = construct.for_sample(cfg, r)
        rec = {"id": r["id"], "name": names.get(r["id"], r["id"]), "group": groups.get(r["id"], ""), "library": r.get("adapters") or "",
               "files": [_libname(l) for l in (view["count"].get("libraries") or [])], "paired": (view.get("merge") or {}).get("mode") == "paired"}
        for part in ("merge", "count", "detail"):
            p = os.path.join(w, "qc", "%s.%s.json" % (r["id"], part))
            rec[part] = json.load(open(p)) if os.path.exists(p) else {}
        c = rec["count"]
        rec["reads"] = c.get("reads_after_cutadapt", 0)
        rec["per_file"] = {f: {"reads": c.get(f + "_reads", 0), "seen": c.get(f + "_unique_seen", 0), "size": c.get(f + "_size", 0)} for f in rec["files"]}
        rec["matched"] = sum(v["reads"] for v in rec["per_file"].values())
        rec["read_pairs"] = rec["merge"].get("read_pairs", 0)
        rec["merged"] = rec["merge"].get("assembled", rec["read_pairs"])
        rec["adapters_found"] = rec["merge"].get("adapters_found", rec["merge"].get("flank_trimmed", rec["reads"]))
        out.append(rec)
    order = []
    for r in out:
        if r["group"] not in order:
            order.append(r["group"])
    out.sort(key=lambda r: order.index(r["group"]))
    return out


def _write(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


# ---------------------------------------------------------------- tables
def tables(cfg, recs, d):
    w = cfg["workdir"]
    # funnel: where the reads went
    _write(os.path.join(d, "read_funnel.csv"),
           ["sample", "group", "read_pairs", "merged_by_PEAR", "percent_merged", "adapters_found_by_cutadapt", "percent_adapters_found",
            "matched_library", "percent_matched_of_read_pairs"],
           [[r["name"], r["group"], r["read_pairs"], r["merged"], _pct(r["merged"], r["read_pairs"]), r["adapters_found"],
             _pct(r["adapters_found"], r["merged"]), r["matched"], _pct(r["matched"], r["read_pairs"])] for r in recs])
    # report 2: percent matching AND library coverage (two different questions)
    files = []
    for r in recs:
        for f in r["files"]:
            if f not in files:
                files.append(f)
    rows = []
    for r in recs:
        seen = sum(v["seen"] for v in r["per_file"].values())
        size = sum(v["size"] for v in r["per_file"].values())
        rows.append([r["name"], r["group"], r["reads"], r["matched"], r["reads"] - r["matched"], _pct(r["matched"], r["reads"]),
                     "%d / %d" % (r["matched"], r["reads"]), seen, size, _pct(seen, size), "%d / %d" % (seen, size)]
                    + [x for f in files for x in ((r["per_file"][f]["reads"], _pct(r["per_file"][f]["reads"], r["reads"]),
                                                   _pct(r["per_file"][f]["seen"], r["per_file"][f]["size"])) if f in r["per_file"] else ("", "", ""))])
    _write(os.path.join(d, "percent_matching.csv"),
           ["sample", "group", "reads_after_PEAR_and_cutadapt", "reads_matching_library", "reads_not_matching", "percent_matching",
            "percent_matching_fraction", "library_sequences_seen", "library_sequences_total", "percent_library_coverage", "coverage_fraction"]
           + [x for f in files for x in (f + "_reads", f + "_percent_matching", f + "_percent_coverage")], rows)
    # report 3: read lengths, matched vs unmatched
    rows = []
    for r in recs:
        lm, lu = r["detail"].get("len_matched", {}), r["detail"].get("len_unmatched", {})
        for L in sorted({int(x) for x in lm} | {int(x) for x in lu}):
            rows.append([r["name"], r["group"], L, lm.get(str(L), 0), lu.get(str(L), 0)])
    _write(os.path.join(d, "read_lengths.csv"), ["sample", "group", "length", "matched_reads", "unmatched_reads"], rows)
    rows = []
    for r in recs:
        for kind, key in (("matched", "len_matched"), ("unmatched", "len_unmatched")):
            dist = r["detail"].get(key, {})
            tot = sum(dist.values())
            for L, n in sorted(dist.items(), key=lambda x: -x[1])[:5]:
                rows.append([r["name"], kind, int(L), n, _pct(n, tot)])
    _write(os.path.join(d, "read_lengths_most_common.csv"), ["sample", "reads", "length", "read_count", "percent_of_those_reads"], rows)
    # report 4: unmatched reads, translated
    head = ["sample", "group", "unmatched_reads", "unmatched_unique_sequences"]
    for k, _ in CATEGORIES:
        head += ["%s_reads" % k, "%s_percent_of_reads" % k, "%s_unique" % k, "%s_percent_of_unique" % k]
    rows = []
    for r in recs:
        dt = r["detail"]
        row = [r["name"], r["group"], dt.get("unmatched_reads", ""), dt.get("unmatched_unique", "")]
        for k, _ in CATEGORIES:
            a, b = dt.get("by_reads", {}).get(k, 0), dt.get("by_unique", {}).get(k, 0)
            row += [a, _pct(a, dt.get("unmatched_reads", 0)), b, _pct(b, dt.get("unmatched_unique", 0))]
        rows.append(row)
    _write(os.path.join(d, "unmatched_translated.csv"), head, rows)
    _write(os.path.join(d, "unmatched_top_sequences.csv"), ["sample", "rank", "read_count", "dna", "protein", "category", "library_sequence_it_translates_to"],
           [[r["name"], i + 1, t["count"], t["dna"], t["protein"], t["category"], t["library_id"]] for r in recs for i, t in enumerate(r["detail"].get("top", [])[:50])])
    # report 1: combined counts = each library file with one count column per sample (all rows, original order, zeros kept)
    counts = {}
    for r in recs:
        p = os.path.join(w, "counts", r["id"] + ".csv")
        c = {}
        if os.path.exists(p):
            with open(p, newline="") as fh:
                rd = csv.reader(fh)
                next(rd, None)
                for row in rd:
                    c[row[0]] = int(row[1])
        counts[r["id"]] = c
    pooled, combined = [], []
    by_lib = {}
    for r in recs:
        by_lib.setdefault(r["library"], []).append(r)
    from . import samples as samplemod
    manifest_rows = {x["id"]: x for x in samplemod.read_manifest(w)}
    for lib_id, members in by_lib.items():
        if members[0]["paired"]:
            continue                                   # paired mode counts insert start|end keys, not whole sequences
        view = construct.for_sample(cfg, manifest_rows[members[0]["id"]])
        for spec in view["count"].get("libraries") or []:
            res = libmod.resolve(spec)
            out = os.path.join(d, "combined_counts_%s.csv" % _libname(spec))
            seen = total = 0
            with libmod._open(spec["path"]) as fi, open(out, "w", newline="") as fo:
                rd, wr = csv.reader(fi, delimiter=res["delimiter"]), csv.writer(fo)
                if res["header"]:
                    wr.writerow(next(rd) + [m["name"] for m in members])
                else:
                    wr.writerow(["column_%d" % (i + 1) for i in range(len(res["columns"]))] + [m["name"] for m in members])
                for row in rd:
                    key = construct.strip_library_seq(row[res["seq_idx"]], spec, view) if len(row) > res["seq_idx"] and row[res["seq_idx"]].strip() else None
                    vals = [counts[m["id"]].get(key, 0) if key is not None else 0 for m in members]
                    wr.writerow(row + vals)
                    total += 1
                    seen += 1 if any(vals) else 0
            combined.append(os.path.basename(out))
            pooled.append([lib_id, _libname(spec), len(members), seen, total, _pct(seen, total), "%d / %d" % (seen, total)])
    _write(os.path.join(d, "library_coverage_pooled.csv"),
           ["library", "library_file", "samples_pooled", "library_sequences_seen_in_any_sample", "library_sequences_total", "percent_library_coverage", "coverage_fraction"], pooled)
    return {"files": files, "combined": combined, "pooled": pooled}


# ---------------------------------------------------------------- plots
def _style(ax, recs, ylabel, title):
    ax.set_ylabel(ylabel, color=NAVY, fontweight="bold")
    ax.set_title(title, color=NAVY, fontweight="bold")
    ax.set_xticks(range(len(recs)))
    ax.set_xticklabels([r["name"] for r in recs], rotation=90, fontsize=8)
    ax.grid(axis="y", color="#D5E2DF", linewidth=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    groups = [r["group"] for r in recs]
    if len(set(groups)) > 1:                           # dividing lines and labels between groups
        start = 0
        top = ax.get_ylim()[1]
        for i in range(1, len(recs) + 1):
            if i == len(recs) or groups[i] != groups[start]:
                if i < len(recs):
                    ax.axvline(i - 0.5, color="#6B7C85", linestyle="--", linewidth=1.5)
                ax.text((start + i - 1) / 2.0, top * 0.97, groups[start] or "no group", ha="center", va="top", color=NAVY, fontweight="bold")
                start = i


def _save(fig, d, name):
    fig.tight_layout()
    fig.savefig(os.path.join(d, name + ".png"), dpi=130)
    fig.savefig(os.path.join(d, name + ".pdf"))
    return name


def plots(recs, info, d):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    made = []
    n = len(recs)
    wide = (max(8, 0.42 * n + 3), 4.6)
    x = list(range(n))
    # 1. library match per sample, stacked by library file (the owner's "library intersection" plot)
    fig, ax = plt.subplots(figsize=wide)
    bottom = [0.0] * n
    for k, f in enumerate(info["files"]):
        vals = [_pct(r["per_file"][f]["reads"], r["reads"]) if f in r["per_file"] else 0 for r in recs]
        ax.bar(x, vals, bottom=bottom, color=PALETTE[k % len(PALETTE)], edgecolor=NAVY, linewidth=0.5, label=f)
        bottom = [b + v for b, v in zip(bottom, vals)]
    ax.axhline(50, color=ORANGE, linestyle="--", linewidth=1)
    ax.set_ylim(0, max(60, max(bottom or [0]) * 1.18))
    _style(ax, recs, "Reads matching the library (%)", "Percent matching by sample (stacked by library file)")
    ax.legend(loc="upper right", fontsize=8, frameon=True)
    made.append(_save(fig, d, "percent_matching"))
    plt.close(fig)
    # 2. each sample's share of the sequencing
    fig, ax = plt.subplots(figsize=wide)
    total = sum(r["read_pairs"] for r in recs) or 1
    glist = []
    for r in recs:
        if r["group"] not in glist:
            glist.append(r["group"])
    for g in glist:
        xs = [i for i, r in enumerate(recs) if r["group"] == g]
        ax.bar(xs, [100.0 * recs[i]["read_pairs"] / total for i in xs], color=PALETTE[glist.index(g) % len(PALETTE)], edgecolor=NAVY, linewidth=0.5, label=g or "samples")
    ax.set_ylim(0, max(100.0 * r["read_pairs"] / total for r in recs) * 1.2 if recs else 1)
    _style(ax, recs, "% of all read pairs in this run", "Sequencing depth per sample (share of total reads)")
    if len(glist) > 1:
        ax.legend(loc="upper right", fontsize=8)
    made.append(_save(fig, d, "sequencing_depth"))
    plt.close(fig)
    # 3. library coverage
    fig, ax = plt.subplots(figsize=wide)
    cov = [_pct(sum(v["seen"] for v in r["per_file"].values()), sum(v["size"] for v in r["per_file"].values())) for r in recs]
    ax.bar(x, cov, color=ORANGE, edgecolor=NAVY, linewidth=0.5)
    ax.set_ylim(0, max(10, max(cov or [0]) * 1.2))
    _style(ax, recs, "Library sequences seen at least once (%)", "Library coverage by sample")
    made.append(_save(fig, d, "library_coverage"))
    plt.close(fig)
    # 4. read funnel
    fig, ax = plt.subplots(figsize=wide)
    for k, (key, label) in enumerate((("merged", "Merged by PEAR"), ("adapters_found", "Adapters found by cutadapt"), ("matched", "Matched the library"))):
        ax.bar([i + (k - 1) * 0.27 for i in x], [_pct(r[key], r["read_pairs"]) for r in recs], width=0.27, color=[PALETTE[0], AMBER, ORANGE][k], edgecolor=NAVY, linewidth=0.4, label=label)
    ax.set_ylim(0, 125)
    _style(ax, recs, "% of read pairs from the sequencer", "Where the reads went")
    ax.legend(loc="upper right", fontsize=8, ncol=3)
    made.append(_save(fig, d, "read_funnel"))
    plt.close(fig)
    # 5. what the unmatched reads are
    if any(r["detail"].get("unmatched_reads") for r in recs):
        fig, ax = plt.subplots(figsize=wide)
        bottom = [0.0] * n
        for k, (key, label) in enumerate(CATEGORIES):
            vals = [_pct(r["detail"].get("by_reads", {}).get(key, 0), r["detail"].get("unmatched_reads", 0)) for r in recs]
            ax.bar(x, vals, bottom=bottom, color=[AMBER, PALETTE[0], "#F28B82", PALETTE[3], "#B5CFDA"][k], edgecolor=NAVY, linewidth=0.4, label=label)
            bottom = [b + v for b, v in zip(bottom, vals)]
        ax.set_ylim(0, 128)
        _style(ax, recs, "% of unmatched reads", "Unmatched reads, translated to protein")
        ax.legend(loc="upper right", fontsize=7, ncol=3)
        made.append(_save(fig, d, "unmatched_translated"))
        plt.close(fig)
        # 6. read lengths, matched vs unmatched (one small panel per sample)
        cols = min(4, n)
        rows_n = (n + cols - 1) // cols
        fig, axes = plt.subplots(rows_n, cols, figsize=(4.2 * cols, 2.7 * rows_n), squeeze=False)
        for i, r in enumerate(recs):
            a = axes[i // cols][i % cols]
            lm = {int(k): v for k, v in r["detail"].get("len_matched", {}).items()}
            lu = {int(k): v for k, v in r["detail"].get("len_unmatched", {}).items()}
            if lu:
                a.bar(list(lu), list(lu.values()), width=1.0, color=ORANGE, alpha=0.75, label="unmatched")
            if lm:
                a.bar(list(lm), list(lm.values()), width=1.0, color=PALETTE[0], alpha=0.85, label="matched")
                for L in sorted(lm, key=lambda k: -lm[k])[:2]:
                    a.axvline(L, color=NAVY, linestyle=":", linewidth=1)     # the expected library lengths
            a.set_title(r["name"], fontsize=9, color=NAVY)
            a.set_yscale("log")
            a.tick_params(labelsize=7)
            if i == 0:
                a.legend(fontsize=7)
        for j in range(n, rows_n * cols):
            axes[j // cols][j % cols].axis("off")
        fig.supxlabel("Read length after PEAR and cutadapt (dotted: the commonest library lengths)", fontsize=9, color=NAVY)
        fig.supylabel("Reads (log scale)", fontsize=9, color=NAVY)
        made.append(_save(fig, d, "read_lengths"))
        plt.close(fig)
    return made


# ---------------------------------------------------------------- run record, methods, report
def _version(cmd):
    try:
        out = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True, timeout=30).stdout.strip().splitlines()
        return out[0].strip() if out else "unknown"
    except Exception:
        return "unknown"


def methods(cfg, recs, versions):
    sets = cfg.get("adapter_sets") or {}
    modes = sorted({(a.get("mode") or "pear") for a in sets.values()} or {(cfg.get("merge") or {}).get("mode", "pear")})
    err = sorted({str(a.get("error_rate", 0.1)) for a in sets.values()} or {"0.1"})
    parts = ["Sequencing reads from %d samples were processed with cDNA Display NGS Studio (ngsflow %s)." % (len(recs), versions.get("ngsflow", ""))]
    if "pear" in modes:
        parts.append("Paired-end reads were merged with %s." % versions.get("pear", "PEAR"))
    if "paired" in modes:
        parts.append("For constructs whose read pairs do not overlap, each pair was represented by the start of the insert (read 1) and its end (read 2).")
    parts.append("Constant flanking sequences were removed with %s (maximum error rate %s; reads lacking the flanks were discarded; both orientations were searched where enabled)."
                 % (versions.get("cutadapt", "cutadapt"), ", ".join(err)))
    parts.append("Each trimmed read was compared with the reference library, and only exact matches to a library sequence were counted. "
                 "Percent matching is the number of reads matching a library sequence divided by the number of reads after merging and trimming; "
                 "library coverage is the number of library sequences observed at least once divided by the number of sequences in the library.")
    parts.append("Unmatched reads were translated from the first base after trimming and classified as synonymous (protein identical to a library sequence), "
                 "amino acid change, premature stop codon, length not a multiple of three, or other.")
    return " ".join(parts)


def run_record(cfg, versions):
    """run.json: what is needed to understand and repeat this run (PRD X1)."""
    run_dir = cfg["_base"]
    rec = {}
    p = os.path.join(run_dir, "run.json")
    if os.path.exists(p):
        rec = json.load(open(p))
    st = os.path.join(run_dir, "run_state.json")
    if os.path.exists(st):
        s = json.load(open(st))
        rec["job_ids"] = [{"time": sub["time"], "jobs": [{"step": j["step"], "job_id": j["job_id"]} for j in sub["jobs"]]} for sub in s.get("submissions", [])]
        rec.setdefault("manifest_version", s.get("manifest_version"))
    ip = os.path.join(cfg["workdir"], "inputs.json")
    if os.path.exists(ip):
        rec["inputs"] = json.load(open(ip))
    rec["tool_versions"] = versions
    rec["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    json.dump(rec, open(p, "w"), indent=1)
    return rec


def html_report(cfg, recs, info, made, text, d):
    esc = lambda s: str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    img = lambda n: '<figure><img alt="%s" src="data:image/png;base64,%s"></figure>' % (esc(n.replace("_", " ")), base64.b64encode(open(os.path.join(d, n + ".png"), "rb").read()).decode())

    def table(name, limit=200):
        p = os.path.join(d, name)
        if not os.path.exists(p):
            return ""
        with open(p, newline="") as fh:
            rows = list(csv.reader(fh))[:limit + 1]
        return "<div class=scroll><table><tr>%s</tr>%s</table></div>" % (
            "".join("<th>%s</th>" % esc(c.replace("_", " ")) for c in rows[0]),
            "".join("<tr>%s</tr>" % "".join("<td>%s</td>" % esc(c) for c in r) for r in rows[1:]))
    sections = [
        ("Where the reads went", "For every sample: read pairs from the sequencer, how many PEAR merged, how many had the adapters found by cutadapt, and how many matched the library.", "read_funnel", "read_funnel.csv"),
        ("Percent matching", "How much of the sequencing is our library? Reads that match a library sequence divided by all reads after PEAR and cutadapt.", "percent_matching", "percent_matching.csv"),
        ("Library coverage", "How much of our library did we see? Library sequences seen at least once divided by the sequences in the library. Deeper sequencing raises coverage; it hardly changes matching.", "library_coverage", "library_coverage_pooled.csv"),
        ("Sequencing depth per sample", "Each sample's share of all read pairs in this run.", "sequencing_depth", None),
        ("Read lengths", "Lengths after PEAR and cutadapt, for reads that match the library and reads that do not.", "read_lengths", "read_lengths_most_common.csv"),
        ("Unmatched reads, translated", "Each unmatched read is translated to protein. Synonymous means the DNA differs from the library but the protein is identical to a library sequence.", "unmatched_translated", "unmatched_translated.csv"),
    ]
    body = []
    for title, lead, plot, tab in sections:
        body.append("<section><h2>%s</h2><p>%s</p>%s%s</section>" % (esc(title), esc(lead), img(plot) if plot in made else "", table(tab) if tab else ""))
    page = """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Run report: %s</title><style>
body{font:15px/1.5 system-ui,sans-serif;max-width:1100px;margin:2rem auto;padding:0 16px;color:#023047;background:#fff}
h1{margin-bottom:.2rem}h2{margin:2rem 0 .3rem;border-bottom:3px solid #FFB703;padding-bottom:.2rem}
figure{margin:12px 0}img{max-width:100%%;height:auto}.scroll{overflow-x:auto}
table{border-collapse:collapse;font-size:13px}th,td{padding:4px 10px;border-bottom:1px solid #D5E2DF;text-align:left;white-space:nowrap}th{background:#EAF4F8}
.methods{background:#FDEBD8;border-radius:10px;padding:12px 16px}small{color:#4F6670}
</style><h1>Run report: %s</h1><small>%d samples · finished %s · cDNA Display NGS Studio</small>
<section><h2>Methods</h2><p class="methods">%s</p></section>%s
<section><h2>Files</h2><p>Combined counts (the library table with one count column per sample): %s. All tables and plots are in the <code>reports</code> folder of this run.</p></section></html>""" % (
        esc(cfg.get("project", "")), esc(cfg.get("project", "")), len(recs), time.strftime("%Y-%m-%d %H:%M"), esc(text), "".join(body),
        ", ".join("<code>%s</code>" % esc(c) for c in info["combined"]) or "not available for this run")
    open(os.path.join(d, "run_report.html"), "w").write(page)


def build(cfg):
    d = os.path.join(cfg["workdir"], "reports")
    os.makedirs(d, exist_ok=True)
    recs = gather(cfg)
    info = tables(cfg, recs, d)
    made = plots(recs, info, d)
    t = cfg.get("tools") or {}
    from . import __version__
    versions = {"ngsflow": __version__, "pear": _version([t.get("pear", "pear"), "--version"]),
                "cutadapt": "cutadapt " + _version([t.get("cutadapt", "cutadapt"), "--version"])}
    text = methods(cfg, recs, versions)
    open(os.path.join(d, "methods.txt"), "w").write(text + "\n")
    html_report(cfg, recs, info, made, text, d)
    run_record(cfg, versions)
    print("reports written to", d, "| plots:", ", ".join(made))
