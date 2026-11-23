"""Reference library tables: any CSV/TSV (optionally .gz), sequence column given by NAME or number.

Library spec (in an adapter set or count.libraries):
    {"path": "/path/lib.csv", "seq_col": "dna_seq", "id_col": "design_name", "name": "lib1"}
seq_col / id_col may be a column name (needs a header row) or a 0-based number.
seq_col omitted -> the column that looks like DNA is used. A header row is detected automatically.
"""
import csv
import gzip
import os
import re

DNA_RE = re.compile(r"^[ACGTNacgtn]{20,}$")


class LibraryError(Exception):
    pass


def _open(path):
    return gzip.open(path, "rt", newline="") if path.endswith(".gz") else open(path, newline="")


def _delim(path, first):
    p = path[:-3] if path.endswith(".gz") else path
    if p.endswith((".tsv", ".tab", ".txt")) or ("\t" in first and "," not in first):
        return "\t"
    return ","


def peek(path, n=20):
    if not os.path.exists(path):
        raise LibraryError("library file not found: %s" % path)
    with _open(path) as fh:
        first = fh.readline()
        d = _delim(path, first)
        rows = [next(csv.reader([first], delimiter=d))]
        for i, row in enumerate(csv.reader(fh, delimiter=d)):
            if i >= n:
                break
            rows.append(row)
    return d, rows


def resolve(spec):
    """Work out delimiter, header and column positions. Raises LibraryError with a readable message."""
    path = spec["path"]
    d, rows = peek(path)
    first = rows[0]
    seqc = spec.get("seq_col", spec.get("seq_column"))
    idc = spec.get("id_col", spec.get("id_column"))
    by_name = lambda c: isinstance(c, str) and not c.strip().isdigit()
    header = spec.get("header")
    if header is None:
        header = not any(DNA_RE.match(x.strip()) for x in first)    # a DNA-looking first row = data, not a header
    cols = [c.strip() for c in first] if header else ["column %d" % i for i in range(len(first))]
    shown = ", ".join("%r" % c for c in cols) if header else "%d unnamed columns (no header row): use numbers 0-%d" % (len(cols), len(cols) - 1)

    def idx(c, what):
        if c is None or c == "":
            return None
        if isinstance(c, int) or str(c).strip().isdigit():
            i = int(c)
            if i >= len(first):
                raise LibraryError("%s: %s column %d doesn't exist. Columns: %s" % (os.path.basename(path), what, i, shown))
            return i
        if not header:
            raise LibraryError("%s has no header row, so columns can't be found by name ('%s'). %s" % (os.path.basename(path), c, shown))
        if c.strip() not in cols:
            raise LibraryError("%s: no %s column named '%s'. Columns: %s" % (os.path.basename(path), what, c, shown))
        return cols.index(c.strip())

    si = idx(seqc, "sequence")
    data = rows[1:] if header else rows
    if si is None:
        scores = [sum(1 for r in data if len(r) > i and DNA_RE.match(r[i].strip())) for i in range(len(first))]
        si = max(range(len(scores)), key=lambda i: scores[i]) if scores else None
        if si is None or scores[si] < max(1, len(data) // 2):
            raise LibraryError("%s: couldn't find a DNA sequence column; set seq_col. Columns: %s" % (os.path.basename(path), shown))
    good = sum(1 for r in data if len(r) > si and DNA_RE.match(r[si].strip()))
    if data and good < len(data) // 2:
        raise LibraryError("%s: column %r doesn't look like DNA (only %d of the first %d rows do). Columns: %s"
                           % (os.path.basename(path), cols[si], good, len(data), shown))
    return {"delimiter": d, "header": header, "seq_idx": si, "id_idx": idx(idc, "id"), "columns": cols,
            "example": data[0][si][:60] + "…" if data else ""}


def iter_entries(spec):
    """Yield (sequence, id_or_None) for every row."""
    r = resolve(spec)
    with _open(spec["path"]) as fh:
        rd = csv.reader(fh, delimiter=r["delimiter"])
        if r["header"]:
            next(rd, None)
        si, ii = r["seq_idx"], r["id_idx"]
        for row in rd:
            if len(row) > si and row[si].strip():
                yield row[si].strip(), (row[ii].strip() if ii is not None and len(row) > ii else None)


def detect_ends(spec, n=3000):
    """Suggest the constant sequences at the start and end of a library's sequences.

    spec may be ONE library file spec or a LIST of them: with a list, the first n rows of every file are pooled,
    so the answer is what all the files have in common. Returns {"start", "end", "rows", "files"}."""
    from . import construct
    specs = spec if isinstance(spec, (list, tuple)) else [spec]
    seqs = []
    for sp in specs:
        for i, (seq, _) in enumerate(iter_entries(sp)):
            if i >= n:
                break
            seqs.append(seq.upper())
    # only extend while nearly ALL sequences agree, so the suggestion stops before the variable region
    kw = dict(min_frac=0.3, ext_frac=0.97)
    first = construct.discover_flank(seqs, "start", **kw)
    if first:   # some files store sequences in reverse complement: turn those round, then detect again
        m = first["sequence"][:14]
        seqs = [x if m in x[:80] or m not in construct.revcomp(x)[:80] else construct.revcomp(x) for x in seqs]
    start, end = construct.discover_flank(seqs, "start", **kw), construct.discover_flank(seqs, "end", **kw)
    # an adapter must be on (nearly) every sequence of every file, otherwise it is not a shared adapter
    start = start if start and start["reads_with_it_pct"] >= 97 else None
    end = end if end and end["reads_with_it_pct"] >= 97 else None
    return {"start": start, "end": end, "rows": len(seqs), "files": len(specs)}
