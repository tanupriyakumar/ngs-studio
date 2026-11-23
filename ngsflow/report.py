"""Plain-English HTML report from ngsflow_out/qc_summary.tsv."""
import csv
import html
import os


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def judge(row, qc, libs):
    """Return (status, [plain-English notes])."""
    notes, status = [], "pass"

    def bump(s):
        nonlocal status
        if s == "fail" or status == "pass":
            status = s
    reads = _f(row.get("reads_after_cutadapt"))
    if reads is None:
        return "fail", ["This sample has no results. Its job may have failed - check the logs folder."]
    if reads < qc.get("min_reads", 0):
        bump("warn"); notes.append("Low read depth (%s reads). Counts for rare variants will be noisy." % format(int(reads), ","))
    asm, pairs = _f(row.get("assembled")), _f(row.get("read_pairs"))
    if asm is not None and pairs:
        pct = 100 * asm / pairs
        if pct < qc.get("min_assembled_pct", 0):
            bump("warn"); notes.append("Only %.0f%% of read pairs could be merged. This often means a poor-quality run or an unexpected amplicon length." % pct)
    best = max([_f(row.get("%s_pct" % l)) or 0 for l in libs] + [0])
    tot = sum(_f(row.get("%s_pct" % l)) or 0 for l in libs)
    if libs and tot < qc.get("min_library_pct", 0):
        bump("fail"); notes.append("Only %.0f%% of reads matched your library. This usually means the wrong experiment type was chosen, or the sample failed in the lab." % tot)
    if not notes:
        notes.append("Looks good: %.0f%% of reads matched the library." % tot if libs else "Looks good: %s reads passed flank trimming." % format(int(reads), ","))
    return status, notes


def build(workdir, cfg):
    rows = list(csv.DictReader(open(os.path.join(workdir, "qc_summary.tsv")), delimiter="\t"))
    from .worker import _libname
    libs = sorted({_libname(l) for l in (cfg["count"].get("libraries") or [])} |
                  {_libname(l) for a in (cfg.get("adapter_sets") or {}).values() for l in a.get("libraries") or []})
    qc = cfg.get("qc") or {}
    mx = max([_f(r.get("reads_after_cutadapt")) or 0 for r in rows] + [1])
    cards, counts = [], {"pass": 0, "warn": 0, "fail": 0}
    for r in rows:
        st, notes = judge(r, qc, libs)
        counts[st] += 1
        w = 100 * (_f(r.get("reads_after_cutadapt")) or 0) / mx
        det = "".join("<tr><td>%s</td><td>%s</td></tr>" % (html.escape(l), "%s%%" % r.get("%s_pct" % l, "?")) for l in libs)
        cards.append(
            '<div class="card %s"><div class="hd"><b>%s</b><span class="badge">%s</span></div>'
            '<div class="bar"><i style="width:%.1f%%"></i></div><div class="sub">%s reads</div>'
            '<ul>%s</ul><table>%s</table></div>' % (
                st, html.escape(r.get("name") or r["sample"]), {"pass": "Pass", "warn": "Check", "fail": "Problem"}[st], w,
                format(int(_f(r.get("reads_after_cutadapt")) or 0), ","), "".join("<li>%s</li>" % html.escape(n) for n in notes), det))
    page = """<!doctype html><meta charset=utf-8><meta name=viewport content="width=device-width,initial-scale=1">
<title>Sequencing report</title><style>
body{font:15px system-ui,sans-serif;max-width:900px;margin:2rem auto;padding:0 16px;color:#222;background:#fff}
h1{margin-bottom:.2rem}.sum{color:#555;margin-bottom:1.5rem}
.card{border:1px solid #ddd;border-left:6px solid #888;border-radius:6px;padding:12px 16px;margin:12px 0}
.card.pass{border-left-color:#2e8b57}.card.warn{border-left-color:#d98e04}.card.fail{border-left-color:#c0392b}
.hd{display:flex;justify-content:space-between}.badge{font-size:12px;padding:2px 8px;border-radius:10px;background:#eee}
.bar{height:8px;background:#eee;border-radius:4px;margin:8px 0 2px}.bar i{display:block;height:8px;background:#4a78c2;border-radius:4px}
.sub{font-size:12px;color:#666}table{font-size:13px;color:#555}td{padding-right:16px}ul{margin:8px 0}
@media(prefers-color-scheme:dark){body{background:#181818;color:#ddd}.card{border-color:#444}.bar,.badge{background:#333}.sum,.sub,table{color:#aaa}}
</style><h1>Sequencing report</h1><div class=sum>%s samples: %d passed, %d to check, %d with problems.
Bars compare read depth across samples. Full numbers are in qc_summary.tsv.</div>%s""" % (
        len(rows), counts["pass"], counts["warn"], counts["fail"], "".join(cards))
    out = os.path.join(workdir, "report.html")
    open(out, "w").write(page)
    return out
