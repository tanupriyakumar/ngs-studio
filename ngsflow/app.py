"""Point-and-click ngsflow inside a Jupyter notebook (needs ipywidgets).

    from ngsflow.app import app
    app()

No code to edit: tabs walk through Project -> Files -> Adapters & library -> Check & run -> Results.
Heavy work is submitted as Slurm jobs; this only writes small files and reads small results.
"""
import html
import json
import os
import re

import ipywidgets as W
from IPython.display import HTML, display

from . import checks, construct, nb
from . import library as libmod

DNA = re.compile(r"^[ACGTNacgtn]*$")
MODES = [("Reads overlap: merge R1 + R2 (most common)", "pear"),
         ("Reads don't overlap: use insert start (R1) + end (R2)", "paired"),
         ("Use read 1 only", "r1_only")]


def _box(children, **kw):
    return W.VBox(children, layout=W.Layout(padding="6px 2px", **kw))


def _help(text):
    return W.HTML('<div style="color:#666;font-size:13px;line-height:1.45;margin:2px 0 8px">%s</div>' % text)


def _h(text):
    return W.HTML('<h4 style="margin:10px 0 2px">%s</h4>' % text)


def _msg(out, text, kind="info"):
    if not hasattr(out, "_ngs_log"):
        out._ngs_log = []
    out._ngs_log.append((kind, re.sub(r"<[^>]+>", "", text)))      # plain-text copy (handy for testing/debugging)
    color = {"ok": "#2e7d4f", "err": "#b3261e", "warn": "#b7791f", "info": "#444"}[kind]
    with out:
        display(HTML('<div style="border-left:4px solid %s;padding:6px 10px;margin:6px 0;background:rgba(127,127,127,.07)">%s</div>'
                     % (color, text)))


class Checklist:
    """Tick boxes with Select all / Deselect all and a running count."""

    def __init__(self, height="230px"):
        self.boxes = []
        b_all = W.Button(description="Select all", icon="check-square-o", layout=W.Layout(width="130px"))
        b_none = W.Button(description="Deselect all", icon="square-o", layout=W.Layout(width="130px"))
        b_all.on_click(lambda _: self._set(True))
        b_none.on_click(lambda _: self._set(False))
        self.count = W.HTML()
        self.grid = W.GridBox(layout=W.Layout(grid_template_columns="repeat(auto-fill, 200px)", max_height=height,
                                              overflow="auto", border="1px solid #ddd", padding="4px", width="760px"))
        self.ui = W.VBox([W.HBox([b_all, b_none, self.count]), self.grid])

    def set_options(self, options, checked=()):
        """options: list of (label, value)."""
        checked = set(checked)
        self.boxes = [(W.Checkbox(value=v in checked, description=l, indent=False, layout=W.Layout(width="195px")), v) for l, v in options]
        for b, _ in self.boxes:
            b.observe(self._update, "value")
        self.grid.children = [b for b, _ in self.boxes] or [W.HTML("<i>No samples yet.</i>")]
        self._update()

    def selected(self):
        return [v for b, v in self.boxes if b.value]

    def check(self, values):
        values = set(values)
        for b, v in self.boxes:
            b.value = v in values

    def _set(self, val):
        for b, _ in self.boxes:
            b.value = val

    def _update(self, *_):
        self.count.value = "<span style='color:#666;margin-left:10px'>%d of %d selected</span>" % (len(self.selected()), len(self.boxes))


class App:
    def __init__(self, project_dir=None):
        self.state_file = None
        wide = W.Layout(width="620px")
        style = {"description_width": "150px"}

        # ---------------------------------------------------------------- 1. project
        self.p_name = W.Text(description="Project name", placeholder="e.g. round3_selection", layout=wide, style=style)
        self.p_dir = W.Text(description="Project folder", placeholder="/scratch/you/round3_selection", layout=wide, style=style)
        accts = checks.user_accounts()
        self.p_acct = W.Dropdown(description="Allocation", options=[("Choose…", "")] + [(a, a) for a in accts],
                                 layout=W.Layout(width="320px"), style=style)
        self.p_btn = W.Button(description="Open / create project", button_style="primary", icon="folder-open",
                              layout=W.Layout(width="220px"))
        self.p_out = W.Output()
        self.p_btn.on_click(self._open_project)
        self.p_name.observe(self._suggest_dir, "value")
        tab1 = _box([_help("Give your analysis a short name and choose where results go. Pick the allocation the jobs "
                           "are charged to (only your own allocations are listed). Re-open an earlier project by "
                           "entering its folder."),
                     self.p_name, self.p_dir, self.p_acct, self.p_btn, self.p_out])

        # ---------------------------------------------------------------- 2. files
        self.f_path = W.Text(description="Folder or files", placeholder="/scratch/you/fastq_folder   or   /path/*_R1_001.fastq.gz",
                             layout=W.Layout(width="720px"), style=style)
        self.f_add = W.Button(description="Add files", button_style="primary", icon="plus", layout=W.Layout(width="160px"))
        self.f_save = W.Button(description="Save sample info", icon="save", layout=W.Layout(width="160px"))
        self.f_out = W.Output()
        self.f_table = W.VBox()
        self.f_add.on_click(self._add_files)
        self.f_save.on_click(self._save_samples)
        tab2 = _box([_help("Paste a folder that contains your <code>*_R1_001.fastq.gz</code> / <code>*_R2_001.fastq.gz</code> "
                           "files and click <b>Add files</b>. Add as many folders as you like; files already added are skipped.<br>"
                           "Then check each sample's <b>name</b> (used in all results) and <b>group</b>, and click <b>Save sample info</b>."),
                     W.HBox([self.f_path, self.f_add]), self.f_out, self.f_table, self.f_save])

        # ---------------------------------------------------------------- 3. adapters + library
        self.cur_set = None          # internal id of the adapter set being edited (None = a new one); never shown
        self.a_saved = W.Dropdown(description="Saved adapter sets", options=[("(none yet)", None)], layout=W.Layout(width="620px"), style=style)
        self.a_new = W.Button(description="New adapter set", icon="plus", layout=W.Layout(width="160px"))
        self.a_new.on_click(self._new_set)
        presets = nb.adapter_presets()
        self.a_preset = W.Dropdown(description="Preset", options=[(k, k) for k in presets] or [("(none)", None)],
                                   layout=W.Layout(width="360px"), style={"description_width": "60px"})
        self.a_std = W.Button(description="Use preset", icon="star", layout=W.Layout(width="130px"), disabled=not presets)
        self.a_std.on_click(self._use_standard)
        self.a_editing = W.HTML()
        self.a_load = W.Button(description="Load", icon="pencil", layout=W.Layout(width="90px"))
        self.a_del = W.Button(description="Delete", icon="trash", button_style="danger", layout=W.Layout(width="90px"))
        self.a_load.on_click(self._load_set)
        self._busy = False             # True while the app itself fills the form (don't react to those changes)
        self.a_saved.observe(self._on_saved_pick, "value")
        self.a_del.on_click(self._delete_set)
        self.a_samples = Checklist()
        self.a_five = W.Textarea(description="5′ adapter", placeholder="sequence cutadapt removes at the START of the read, with everything before it (empty = unknown)",
                                 layout=W.Layout(width="720px", height="48px"), style=style)
        self.a_three = W.Textarea(description="3′ adapter", placeholder="sequence cutadapt removes at the END of the read, with everything after it (empty = unknown)",
                                  layout=W.Layout(width="720px", height="48px"), style=style)
        self.a_five.observe(self._on_adapters_typed, "value")
        self.a_three.observe(self._on_adapters_typed, "value")
        self.a_err = W.BoundedFloatText(description="Allowed mismatch", value=0.1, min=0, max=0.3, step=0.05,
                                        layout=W.Layout(width="260px"), style=style)
        # what is counted: extra read trimming + the library region, independent of the adapters
        self.c_rts = W.BoundedIntText(description="Then remove from read start", value=0, min=0, max=500, layout=W.Layout(width="300px"),
                                      style={"description_width": "190px"})
        self.c_rte = W.BoundedIntText(description="… and from read end", value=0, min=0, max=500, layout=W.Layout(width="260px"),
                                      style={"description_width": "150px"})
        self.l_region = W.RadioButtons(options=[("The same adapters as above (default)", "adapters"),
                                                ("These sequences", "seqs"), ("A number of bases", "bases")],
                                       value="adapters", layout=W.Layout(width="auto"))
        self.l_rb = W.Text(description="Remove up to & incl.", placeholder="sequence at the start of each library entry",
                           layout=W.Layout(width="620px"), style=style)
        self.l_ra = W.Text(description="Remove from", placeholder="sequence at the end of each library entry",
                           layout=W.Layout(width="620px"), style=style)
        self.l_ts = W.BoundedIntText(description="Bases off the start", value=0, min=0, max=1000, layout=W.Layout(width="260px"), style=style)
        self.l_te = W.BoundedIntText(description="Bases off the end", value=0, min=0, max=1000, layout=W.Layout(width="260px"), style=style)
        self.l_detect = W.Button(description="Detect from library", icon="magic", layout=W.Layout(width="180px"), disabled=True)
        self.l_detect.on_click(self._detect_library_ends)
        self.l_region_box = W.VBox()
        self.l_region.observe(lambda ch: self._region_fields(), "value")
        self._region_fields()
        self.a_mode = W.Dropdown(description="Read pairs", options=MODES, value="pear", layout=W.Layout(width="620px"), style=style)
        self.a_either = W.Checkbox(description="Reads can come from either strand", value=True, indent=False)
        self.l_path = W.Text(description="Library file", placeholder="/path/to/library.csv",
                             layout=W.Layout(width="720px"), style=style)
        self.l_look = W.Button(description="Look at file", icon="search", layout=W.Layout(width="160px"))
        self.l_seq = W.Dropdown(description="DNA sequence column", options=[], layout=W.Layout(width="620px"), style=style, disabled=True)
        self.l_id = W.Dropdown(description="Design name column", options=[], layout=W.Layout(width="620px"), style=style, disabled=True)
        self.l_out = W.Output()
        self.l_look.on_click(self._look_library)
        self.a_save = W.Button(description="Save adapter set", button_style="primary", icon="save", layout=W.Layout(width="180px"))
        self.a_out = W.Output()
        self.a_save.on_click(self._save_adapters)
        self.libs = []        # libraries added to the adapter set being edited
        self.l_add = W.Button(description="Add this library", icon="plus", layout=W.Layout(width="160px"), disabled=True)
        self.l_add.on_click(self._add_library)
        self.l_list = W.HTML()
        self.adv = W.ToggleButton(value=False, description="Show advanced settings", icon="sliders", layout=W.Layout(width="230px"))
        self.adv_a = W.VBox([self.a_err])
        self.adv_b = W.VBox([
            _help("<b>Reads:</b> after cutadapt, remove a few more bases (e.g. a barcode or linker that isn't part of the region you count)."),
            W.HBox([self.c_rts, self.c_rte]),
            _help("<b>Library region:</b> which part of each library sequence is compared with the reads. Your library may carry "
                  "different flanks than the adapters; <b>Detect from library</b> suggests its constant start/end."),
            W.HTML("<div style='margin:2px 0 0 4px'>Remove from each library sequence:</div>"), self.l_region, self.l_region_box])
        self.adv.observe(self._show_advanced, "value")
        self._show_advanced(None)
        tab3 = _box([
            _help("An <b>adapter set</b> = how to cut the reads (step A) + what to count (step B) + which samples it applies to (step C). "
                  "Different constructs in one run? Save one adapter set per construct. Picking a saved one loads it into the form.<br>"
                  "<b>Don't know the adapters?</b> Leave them empty, save, and run <i>Check my reads</i>: it suggests them."),
            W.HBox([self.a_saved, self.a_del]),
            W.HBox([self.a_new, self.a_preset, self.a_std]), self.a_editing, self.adv,
            _h("A · Cutadapt adapters: what is cut off the reads"),
            self.a_five, self.a_three, W.HBox([self.a_mode]), self.a_either, self.adv_a,
            _h("B · What to count"),
            _help("<b>Reference library (required):</b> a CSV/TSV of your designs. Paste its path and click <b>Look at file</b>: the DNA column "
                  "is detected for you (change it if needed), optionally pick a design-name column, then <b>Add this library</b>. "
                  "Only reads that exactly match a library design are counted."),
            W.HBox([self.l_path, self.l_look]), self.l_seq, self.l_id, self.adv_b,
            W.HBox([self.l_add]), self.l_out, self.l_list,
            _h("C · Samples that use this adapter set"),
            _help("Tick the samples, or use <b>Select all</b> / <b>Deselect all</b>."),
            self.a_samples.ui, self.a_save, self.a_out])

        # ---------------------------------------------------------------- 4. check & run
        self.r_setup = W.Button(description="1 · Check my setup", icon="check", layout=W.Layout(width="200px"))
        self.r_check = W.Button(description="2 · Check my reads", icon="flask", layout=W.Layout(width="200px"))
        self.r_status = W.Button(description="Refresh status", icon="refresh", layout=W.Layout(width="160px"))
        self.r_run = W.Button(description="3 · Start full run", button_style="success", icon="play", layout=W.Layout(width="200px"))
        self.r_out = W.Output()
        self.r_setup.on_click(self._check_setup)
        self.r_check.on_click(self._check_reads)
        self.r_status.on_click(self._status)
        self.r_run.on_click(self._run_all)
        tab4 = _box([_help("<b>1 · Check my setup</b> looks for mistakes (missing files, wrong library columns, …) and submits nothing.<br>"
                           "<b>2 · Check my reads</b> tests 20,000 reads per adapter set (a few minutes): how many read pairs merge, "
                           "how many contain your flanks, how many match your library, and it <i>suggests flanks</i>. "
                           "Click <b>Refresh status</b> until it shows the result.<br>"
                           "<b>3 · Start full run</b> processes every sample (the read check runs again first; if it fails nothing else starts)."),
                     W.HBox([self.r_setup, self.r_check, self.r_status, self.r_run]), self.r_out])

        # ---------------------------------------------------------------- 5. results
        self.x_report = W.Button(description="Show QC report", icon="file-text", layout=W.Layout(width="180px"))
        self.x_input = W.Dropdown(description="Compare against", options=[("Choose…", None)], layout=W.Layout(width="420px"), style=style)
        self.x_sel = Checklist()
        self.x_min = W.IntText(description="Min. reference reads", value=5, layout=W.Layout(width="260px"), style=style)
        self.x_enr = W.Button(description="Compute enrichment", button_style="primary", icon="bar-chart", layout=W.Layout(width="200px"))
        self.x_out = W.Output()
        self.x_report.on_click(self._report)
        self.x_enr.on_click(self._enrichment)
        self.x_show = W.Button(description="Show enrichment results", icon="refresh", layout=W.Layout(width="220px"))
        self.x_show.on_click(self._show_enrichment)
        tab5 = _box([_help("After the run has finished: the QC report (one card per sample with a plain-English verdict), and "
                           "enrichment = log2(reads-per-million in a sample ÷ in the reference sample). "
                           "All result files are in <code>ngsflow_out/</code> inside your project folder."),
                     self.x_report, _h("Enrichment"),
                     _help("Choose the sample to <b>compare against</b> (the reference), tick the samples to compare (or "
                           "<b>Select all</b> / <b>Deselect all</b>), then <b>Compute enrichment</b>. It runs as a short Slurm job "
                           "(the count table is large); click <b>Show enrichment results</b> after a minute or two."),
                     self.x_input, W.HTML("<div style='margin:6px 0 2px'>Samples to compare:</div>"), self.x_sel.ui,
                     self.x_min, W.HBox([self.x_enr, self.x_show]), self.x_out])

        self.tabs = W.Tab(children=[tab1, tab2, tab3, tab4, tab5])
        for i, t in enumerate(["1 · Project", "2 · Files", "3 · Adapters & library", "4 · Check & run", "5 · Results"]):
            self.tabs.set_title(i, t)
        self.header = W.HTML('<div style="font-size:18px;font-weight:600;margin:4px 0">ngsflow <span style="font-weight:400;color:#777">'
                             '· cDNA display sequencing → variant counts</span></div><div id="ngsflow-project" style="color:#777"></div>')
        self.steps = W.HTML()
        self.ui = W.VBox([self.header, self.steps, self.tabs])
        for btn in (self.p_btn, self.f_add, self.f_save, self.a_save, self.a_del, self.a_new, self.r_setup, self.r_check,
                    self.r_status, self.r_run, self.x_report, self.x_show):
            btn.on_click(lambda _: self._progress())          # runs after each button's own action
        self._editing()
        self._progress()
        if project_dir:
            self.p_dir.value = project_dir
            self._open_project(None)

    # ================================================================ progress
    TAB_TITLES = ["1 · Project", "2 · Files", "3 · Adapters & library", "4 · Check & run", "5 · Results"]

    def _progress(self):
        """Work out which steps are done (from the files on disk) and redraw the step bar + tab ticks."""
        d = self.pdir if self.state_file else None
        w = os.path.join(d, "ngsflow_out") if d else None
        rows = nb._read_rows(d) if d else []
        sets = nb._load_sets(d) if d else {}
        done = {"project": bool(d), "files": bool(rows)}
        done["adapters"] = bool(rows) and all(r["adapters"] in sets and sets[r["adapters"]].get("libraries") for r in rows)
        st = json.load(open(self.state_file)) if self.state_file and os.path.exists(self.state_file) else {}
        cur = self._setup_hash() if d else None
        same = lambda key: st.get(key) in (None, cur)       # None = submitted before this was tracked
        ck = os.path.join(w, "check", "check.json") if w else None
        try:
            check_ok = bool(ck) and os.path.exists(ck) and json.load(open(ck))["verdict"] == "pass" and same("check_setup")
        except Exception:
            check_ok = False
        done["check"] = done["adapters"] and check_ok
        report = os.path.join(w, "report.html") if w else None
        results = bool(report) and os.path.exists(report) and same("run_setup")
        submitted = bool(w) and os.path.exists(os.path.join(w, "jobs.json")) and same("run_setup")
        done["run"] = results
        done["results"] = results
        steps = [("project", "Project"), ("files", "Files"), ("adapters", "Adapters & library"), ("check", "Read check"),
                 ("run", "Full run"), ("results", "Results")]
        nxt = next((k for k, _ in steps if not done[k]), None)
        chips = []
        for k, label in steps:
            if done[k]:
                style, mark = "background:#e6f4ea;color:#1e6b3a;border-color:#b7dfc3", "✓ "
            elif k == nxt:
                running = k == "run" and submitted
                style, mark = "background:#e8f0fe;color:#1a4fa3;border-color:#a8c2f0;font-weight:600", ("⏳ " if running else "→ ")
            else:
                style, mark = "background:transparent;color:#999;border-color:#ddd", ""
            chips.append("<span style='display:inline-block;padding:3px 11px;margin:2px 0;border:1px solid;border-radius:999px;"
                         "font-size:13px;%s'>%s%s</span>" % (style, mark, label))
        self.steps.value = "<div style='margin:4px 0 8px;line-height:2'>%s</div>" % " <span style='color:#bbb'>›</span> ".join(chips)
        tab_done = [done["project"], done["files"], done["adapters"], done["check"] and done["run"], done["results"]]
        for i, t in enumerate(self.TAB_TITLES):
            self.tabs.set_title(i, ("✓ " if tab_done[i] else "") + t)

    def _setup_hash(self):
        """Fingerprint of what determines the results: adapter sets (minus labels) + which files use which set."""
        import hashlib
        sets = {k: {kk: vv for kk, vv in a.items() if kk != "label"} for k, a in nb._load_sets(self.pdir).items()}
        rows = sorted((r["sample_id"], r["r1"], r["adapters"]) for r in nb._read_rows(self.pdir))
        return hashlib.sha1(json.dumps([sets, rows], sort_keys=True).encode()).hexdigest()[:16]

    def _remember(self, key):
        st = json.load(open(self.state_file))
        st[key] = self._setup_hash()
        json.dump(st, open(self.state_file, "w"))

    # ================================================================ helpers
    @property
    def pdir(self):
        return os.path.abspath(os.path.expanduser(self.p_dir.value.strip()))

    def _need_project(self, out):
        if not self.state_file:
            _msg(out, "First open or create a project in tab <b>1 · Project</b>.", "warn")
            return False
        return True

    def _yaml(self):
        st = json.load(open(self.state_file))
        return nb.write_project(self.pdir, st["name"], st["account"])

    def _quiet(self, fn, *a, **k):
        """Run a helper while hiding its print() chatter."""
        import contextlib
        import io
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            r = fn(*a, **k)
        return r, buf.getvalue()

    # ================================================================ 1. project
    def _suggest_dir(self, change):
        """Fill the folder from the name, but only while the folder is empty or still our own last suggestion."""
        if self.state_file:
            return
        last = getattr(self, "_last_suggest", None)
        if self.p_dir.value and self.p_dir.value != last:
            return
        slug = re.sub(r"\W+", "_", change["new"].strip())
        if slug:
            self._last_suggest = "/scratch/%s/%s" % (os.environ.get("USER", "you"), slug)
            self.p_dir.value = self._last_suggest

    def _open_project(self, _):
        self.p_out.clear_output()
        if not self.p_dir.value.strip():
            return _msg(self.p_out, "Enter a project folder.", "err")
        sf = os.path.join(self.pdir, "app.json")
        st = json.load(open(sf)) if os.path.exists(sf) else {}
        name = self.p_name.value.strip() or st.get("name")
        acct = self.p_acct.value or st.get("account")
        if not name:
            return _msg(self.p_out, "Give the project a name.", "err")
        if not acct:
            return _msg(self.p_out, "Choose the allocation to charge.", "err")
        if acct == "a9009" or acct.startswith("e"):
            return _msg(self.p_out, "Allocation %s can't be used for this." % acct, "err")
        os.makedirs(self.pdir, exist_ok=True)
        st.update(name=name, account=acct)             # keep anything else recorded for this project
        json.dump(st, open(sf, "w"))
        self.state_file = sf
        self.p_name.value = name
        if acct in [v for _, v in self.p_acct.options]:
            self.p_acct.value = acct
        self.header.value = self.header.value.split('<div id="ngsflow-project"')[0] + \
            '<div id="ngsflow-project" style="color:#777">Project <b>%s</b> · %s · %s</div>' % (html.escape(name), html.escape(self.pdir), acct)
        _msg(self.p_out, "Project ready: <code>%s</code>. Next: tab <b>2 · Files</b>." % html.escape(self.pdir), "ok")
        self._refresh_samples()
        self._refresh_sets()
        if hasattr(self, "steps"):
            self._progress()

    # ================================================================ 2. files
    def _add_files(self, _):
        self.f_out.clear_output()
        if not self._need_project(self.f_out):
            return
        src = self.f_path.value.strip()
        if not src:
            return _msg(self.f_out, "Paste a folder (or a pattern like <code>/path/*_R1_001.fastq.gz</code>).", "err")
        if not os.path.exists(os.path.expanduser(src)) and "*" not in src:
            return _msg(self.f_out, "That folder doesn't exist: <code>%s</code>" % html.escape(src), "err")
        _, text = self._quiet(nb.add_files, self.pdir, src)
        lines = [l for l in text.splitlines() if l.strip()]
        kind = "ok" if lines and lines[0].startswith("added") and not lines[0].startswith("added 0 ") else "warn"
        _msg(self.f_out, "<br>".join(html.escape(l) for l in lines) or "Nothing found.", kind)
        if text.startswith("added 0") and "total" in text and " 0 sample" in text:
            _msg(self.f_out, "No <code>*_R1_001.fastq.gz</code> + <code>*_R2_001.fastq.gz</code> pairs were found there.", "err")
        self._refresh_samples()

    def _refresh_samples(self):
        rows = nb._read_rows(self.pdir) if self.state_file else []
        self.rows = rows
        head = W.HBox([W.HTML("<b>%s</b>" % t, layout=W.Layout(width=w)) for t, w in
                       (("file sample id", "260px"), ("name", "170px"), ("group", "110px"))])
        self.f_widgets = []
        lines = [head] if rows else [W.HTML("<i>No files yet.</i>")]
        for r in rows:
            wid = (W.Text(value=r["name"], layout=W.Layout(width="165px")),
                   W.Text(value=r["group"], layout=W.Layout(width="105px")))
            self.f_widgets.append(wid)
            lines.append(W.HBox([W.HTML('<span style="font-family:monospace;font-size:12px">%s</span>' % html.escape(r["sample_id"]),
                                        layout=W.Layout(width="260px"))] + list(wid)))
        self.f_table.children = lines
        names = [r["name"] for r in rows]
        keep_ref = self.x_input.value if self.x_input.value in names else None
        self.x_input.options = [("Choose…", None)] + [(n, n) for n in names]
        self.x_input.value = keep_ref
        self.x_sel.set_options([(n, n) for n in names], checked=names)
        cur = self.cur_set
        mine = [r["sample_id"] for r in rows if cur and r["adapters"] == cur]
        self.a_samples.set_options([(r["name"], r["sample_id"]) for r in rows],
                                   checked=mine or [r["sample_id"] for r in rows if not r["adapters"]] or [r["sample_id"] for r in rows])

    def _save_samples(self, _):
        self.f_out.clear_output()
        if not self._need_project(self.f_out):
            return
        names = [w[0].value.strip() for w in self.f_widgets]
        dup = sorted({n for n in names if names.count(n) > 1})
        if dup or any(not n for n in names):
            return _msg(self.f_out, "Every sample needs a unique, non-empty name (duplicates: %s)." % ", ".join(dup), "err")
        for r, w in zip(self.rows, self.f_widgets):
            r["name"], r["group"] = w[0].value.strip(), w[1].value.strip()      # adapter sets are assigned in tab 3
        nb._write_rows(self.pdir, self.rows)
        _msg(self.f_out, "Saved. Next: tab <b>3 · Adapters & library</b>.", "ok")
        self._refresh_samples()

    # ================================================================ 3. adapters + library
    def _look_library(self, _):
        self.l_out.clear_output()
        path = os.path.abspath(os.path.expanduser(self.l_path.value.strip()))
        try:
            d, rows = libmod.peek(path, 5)
            r = libmod.resolve({"path": path})            # auto-detect: header + DNA column
        except libmod.LibraryError as e:
            self.l_seq.disabled = self.l_id.disabled = self.l_add.disabled = self.l_detect.disabled = True
            return _msg(self.l_out, html.escape(str(e)), "err")
        data = rows[1:] if r["header"] else rows
        opts = []
        for i, c in enumerate(r["columns"]):
            ex = data[0][i] if data and len(data[0]) > i else ""
            opts.append(("%s   (e.g. %s)" % (c, ex[:40] + ("…" if len(ex) > 40 else "")), c if r["header"] else i))
        self.l_seq.options = opts
        self.l_seq.value = opts[r["seq_idx"]][1]
        self.l_id.options = [("(none)", None)] + opts
        guess = [o for i, o in enumerate(opts) if i != r["seq_idx"] and not libmod.DNA_RE.match((data[0][i] if data and len(data[0]) > i else ""))]
        self.l_id.value = guess[0][1] if guess else None
        self.l_seq.disabled = self.l_id.disabled = self.l_add.disabled = self.l_detect.disabled = False
        _msg(self.l_out, "%s, %d columns. I picked the column that looks like DNA; change it if needed, then click <b>Add this library</b>."
             % ("Has a header row" if r["header"] else "No header row (columns are numbered)", len(opts)), "ok")

    def _region_fields(self):
        mode = self.l_region.value
        self.l_region_box.children = {
            "adapters": [W.HTML("<div style='color:#666;font-size:13px;margin-left:24px'>Each library sequence is cut at the cutadapt "
                                "adapters from step A (and flipped if it is stored in reverse complement).</div>")],
            "seqs": [self.l_rb, self.l_ra, self.l_detect],
            "bases": [W.HBox([self.l_ts, self.l_te]), self.l_detect]}[mode]

    def _detect_library_ends(self, _):
        self.l_out.clear_output()
        try:
            r = libmod.detect_ends({"path": os.path.abspath(os.path.expanduser(self.l_path.value.strip())), "seq_col": self.l_seq.value})
        except libmod.LibraryError as e:
            return _msg(self.l_out, html.escape(str(e)), "err")
        st, en = r["start"], r["end"]
        if not st and not en:
            return _msg(self.l_out, "No constant start/end found in the first %d library sequences: they probably contain only the "
                                    "variable region. Choose <i>A number of bases</i> with 0 / 0." % r["rows"], "warn")
        self.l_rb.value = st["sequence"] if st else ""
        self.l_ra.value = en["sequence"] if en else ""
        self.l_ts.value = len(st["sequence"]) if st else 0
        self.l_te.value = len(en["sequence"]) if en else 0
        _msg(self.l_out, "In the first %d library sequences: constant start <code>%s</code> (%s%% of designs), constant end <code>%s</code> "
                         "(%s%%). Filled in above; check them, then <b>Add this library</b>." % (
                             r["rows"], st["sequence"] if st else "—", st["reads_with_it_pct"] if st else "—",
                             en["sequence"] if en else "—", en["reads_with_it_pct"] if en else "—"), "ok")

    def _add_library(self, _):
        self.l_out.clear_output()
        kw = {}
        if self.l_region.value == "seqs":
            rb, ra = re.sub(r"\s+", "", self.l_rb.value).upper(), re.sub(r"\s+", "", self.l_ra.value).upper()
            if not (rb or ra):
                return _msg(self.l_out, "Enter at least one sequence to remove, or choose another option.", "err")
            kw = {"remove_before": rb, "remove_after": ra}
        elif self.l_region.value == "bases":
            kw = {"trim_start": self.l_ts.value, "trim_end": self.l_te.value}
        try:
            spec, _ = self._quiet(nb.library, self.l_path.value.strip(), seq_column=self.l_seq.value, id_column=self.l_id.value, **kw)
        except libmod.LibraryError as e:
            return _msg(self.l_out, html.escape(str(e)), "err")
        if self.l_region.value == "bases" and not (self.l_ts.value or self.l_te.value):
            spec["trim_start"], spec["trim_end"] = 0, 0      # library already holds exactly the counted region
        self.libs = [l for l in self.libs if l["path"] != spec["path"]] + [spec]
        self._show_libs()
        self.l_path.value = ""
        self.l_seq.options = self.l_id.options = []
        self.l_seq.disabled = self.l_id.disabled = self.l_add.disabled = self.l_detect.disabled = True
        self.l_rb.value = self.l_ra.value = ""
        self.l_ts.value = self.l_te.value = 0

    @staticmethod
    def _region_text(l):
        if l.get("strip_5p") or l.get("strip_3p"):
            return "remove up to %s … from %s" % (l.get("strip_5p") or "—", l.get("strip_3p") or "—")
        if l.get("trim_start") is not None or l.get("trim_end") is not None:
            return "remove %s bases from the start, %s from the end" % (l.get("trim_start") or 0, l.get("trim_end") or 0)
        return "cut at the cutadapt adapters"

    def _show_libs(self):
        self.l_list.value = ("<b>Libraries in this adapter set:</b><br>" + "<br>".join(
            "• %s <span style='color:#777'>(sequence: %s%s; %s)</span>" % (html.escape(os.path.basename(l["path"])), l["seq_col"],
                                                                          ", names: %s" % l["id_col"] if l.get("id_col") is not None else "",
                                                                          html.escape(self._region_text(l)))
            for l in self.libs)) if self.libs else "<i style='color:#b3261e'>No library added yet (required).</i>"

    def _show_advanced(self, _):
        on = self.adv.value
        for b in (self.adv_a, self.adv_b):
            b.layout.display = "" if on else "none"
        self.adv.description = "Hide advanced settings" if on else "Show advanced settings"

    @staticmethod
    def _uses_advanced(a):
        return (abs(float(a.get("error_rate", 0.1)) - 0.1) > 1e-9 or a.get("read_trim_start") or a.get("read_trim_end")
                or any(k in l for l in a.get("libraries") or [] for k in ("strip_5p", "strip_3p", "trim_start", "trim_end")))

    def _on_saved_pick(self, change):
        if not self._busy and change["new"] and change["new"] != self.cur_set:
            self._load_set(None)

    def _on_adapters_typed(self, change):
        """If the typed adapters are a known preset's, fill in the rest of that preset."""
        if self._busy or self.libs:
            return
        five = re.sub(r"\s+", "", self.a_five.value).upper()
        three = re.sub(r"\s+", "", self.a_three.value).upper()
        if not (five and three):
            return
        for label, p in nb.adapter_presets().items():
            if p["five_prime_flank"] == five and p["three_prime_flank"] == three:
                self.a_preset.value = label
                self._use_standard(None, recognised=True)
                return

    def _fill(self, a):
        """Put an adapter set's settings into the form without triggering the auto-fill observers."""
        self._busy = True
        try:
            self.a_five.value, self.a_three.value = a["five_prime_flank"], a["three_prime_flank"]
            self.a_mode.value, self.a_either.value = a["mode"], bool(a["either_orientation"])
            self.a_err.value = float(a.get("error_rate", 0.1))
            self.c_rts.value, self.c_rte.value = int(a.get("read_trim_start") or 0), int(a.get("read_trim_end") or 0)
            self.libs = [dict(l) for l in a.get("libraries") or []]
        finally:
            self._busy = False
        self._show_libs()
        if self._uses_advanced(a):
            self.adv.value = True     # never hide settings that are in use

    def _load_set(self, _, quiet=False):
        self.a_out.clear_output()
        name = self.a_saved.value
        if not name:
            return _msg(self.a_out, "No saved adapter set chosen.", "warn")
        a = nb._load_sets(self.pdir)[name]
        self.cur_set = name
        self._fill(a)
        self.a_samples.check([r["sample_id"] for r in nb._read_rows(self.pdir) if r["adapters"] == name])
        self._editing()
        if not quiet:
            _msg(self.a_out, "Loaded%s. Change what you need and click <b>Save adapter set</b>."
                 % (" <b>%s</b>" % html.escape(a["label"]) if a.get("label") else ""), "info")

    def _editing(self):
        self.a_editing.value = ("<span style='color:#666;margin-left:4px'>Editing a saved adapter set. "
                                "Click <b>New adapter set</b> to start a separate one.</span>" if self.cur_set else
                                "<span style='color:#666;margin-left:4px'>Filling in a <b>new</b> adapter set (start from a preset or type the adapters).</span>")

    def _use_standard(self, _, recognised=False):
        """Fill the form from a preset (button), or when typed adapters match one (recognised=True)."""
        self.a_out.clear_output()
        label = self.a_preset.value
        std = nb.adapter_presets().get(label) if label else None
        if not std:
            return _msg(self.a_out, "No preset chosen.", "warn")
        self._fill(std)
        _msg(self.a_out, ("These adapters are <b>%s</b>: filled in the rest. " % html.escape(label) if recognised else "") +
             "Filled in <b>%s</b>. %stick the samples it applies to (step C) and click <b>Save adapter set</b>. "
                         "If you change the adapters%s, it is saved as a custom set." % (
                             html.escape(label), "Now " if std["libraries"] else "<b>Add the reference library</b> for this assay (step B), then ",
                             " or library" if std["libraries"] else ""), "info")

    def _new_set(self, _):
        self.a_out.clear_output()
        self.cur_set = None
        self._fill({"five_prime_flank": "", "three_prime_flank": "", "mode": "pear", "either_orientation": True,
                    "error_rate": 0.1, "libraries": []})
        self._busy = True
        self.a_saved.value = None if None in [v for _, v in self.a_saved.options] else self.a_saved.value
        self._busy = False
        rows = nb._read_rows(self.pdir) if self.state_file else []
        self.a_samples.check([r["sample_id"] for r in rows if not r["adapters"]])
        self._editing()

    def _delete_set(self, _):
        self.a_out.clear_output()
        name = self.a_saved.value
        if not name:
            return _msg(self.a_out, "No saved adapter set chosen.", "warn")
        freed = nb.remove_adapters(self.pdir, name)
        if self.cur_set == name:
            self._new_set(None)
        self._refresh_samples()
        self._refresh_sets()
        _msg(self.a_out, "Deleted.%s" % (" These samples now have no adapter set: %s." % ", ".join(freed) if freed else ""),
             "warn" if freed else "ok")

    def _refresh_sets(self):
        sets = nb._load_sets(self.pdir) if self.state_file else {}
        rows = nb._read_rows(self.pdir) if self.state_file else []
        used = lambda k: sum(1 for r in rows if r["adapters"] == k)
        self._busy = True
        try:
            opts = [("%s · %d sample%s" % (construct.describe_set(a), used(k), "" if used(k) == 1 else "s"), k)
                    for k, a in sets.items()]
            self.a_saved.options = (opts + [("— new adapter set —", None)]) if opts else [("(none yet)", None)]
            self.a_saved.value = self.cur_set if self.cur_set in sets else None
        finally:
            self._busy = False
        fresh = not self.cur_set and not self.libs and not self.a_five.value.strip() and not self.a_three.value.strip()
        if sets and fresh:            # the adapters are already known for this project: show them
            best = max(sets, key=used)
            self._busy = True
            self.a_saved.value = best
            self._busy = False
            self._load_set(None, quiet=True)
        with self.a_out:
            pass
        self.sets = sets
        if sets:
            summary = "".join("<li>%sadapters 5′ <b>%s</b> · 3′ <b>%s</b> · %s%s<br>%s</li>" % (
                ("<b>%s</b>: " % html.escape(a["label"])) if a.get("label") else "",
                a["five_prime_flank"] or "—", a["three_prime_flank"] or "—", a["mode"],
                " · then remove %s/%s read bases" % (a.get("read_trim_start") or 0, a.get("read_trim_end") or 0)
                if (a.get("read_trim_start") or a.get("read_trim_end")) else "",
                "<br>".join("&nbsp;&nbsp;library %s: %s" % (html.escape(os.path.basename(l["path"])), html.escape(self._region_text(l)))
                            for l in a["libraries"]) or "&nbsp;&nbsp;<span style='color:#b3261e'>no library yet (required)</span>")
                for k, a in sets.items())
            self.a_out.clear_output()
            _msg(self.a_out, "Saved adapter sets:<ul style='margin:4px 0'>%s</ul>To change one, pick it under <b>Saved adapter sets</b>." % summary)
        self._editing()

    def _save_adapters(self, _):
        self.a_out.clear_output()
        if not self._need_project(self.a_out):
            return
        five = re.sub(r"\s+", "", self.a_five.value).upper()
        three = re.sub(r"\s+", "", self.a_three.value).upper()
        errs = []
        if not DNA.match(five) or not DNA.match(three):
            errs.append("Adapters may only contain A, C, G, T, N.")
        if self.a_mode.value == "paired" and not (five and three) and (five or three):
            errs.append("'Reads don't overlap' needs both adapters (or leave both empty to get suggestions).")
        if not self.libs:
            errs.append("Add a reference library (step B): paste its path, click <b>Look at file</b>, then <b>Add this library</b>.")
        if self.l_path.value.strip() and not any(l["path"] == os.path.abspath(os.path.expanduser(self.l_path.value.strip())) for l in self.libs):
            errs.append("You entered a library file but didn't click <b>Add this library</b>.")
        if errs:
            return _msg(self.a_out, "<br>".join(errs), "err")
        samples = self.a_samples.selected()
        if not samples:
            return _msg(self.a_out, "Tick at least one sample that uses this adapter set.", "err")
        sid, text = self._quiet(nb.add_adapters, self.pdir, five_prime_flank=five, three_prime_flank=three,
                                mode=self.a_mode.value, either_orientation=self.a_either.value, libraries=self.libs, samples=samples,
                                error_rate=self.a_err.value, read_trim_start=self.c_rts.value, read_trim_end=self.c_rte.value,
                                set_id=self.cur_set)
        self.cur_set = sid                         # keep editing the set that was just saved
        self._refresh_samples()
        self._refresh_sets()
        _msg(self.a_out, "Saved, for %d sample(s).%s Next: tab <b>4 · Check & run</b>." % (
            len(samples), "" if five or three else " (No adapters yet: <i>Check my reads</i> will suggest them.)"), "ok")

    # ================================================================ 4. check & run
    def _run_cli(self, fn, *a):
        ok, text = self._quiet(fn, *a)
        return ok, text

    def _preflight_html(self, text):
        out = []
        for l in text.splitlines():
            if l.startswith("ERROR"):
                out.append(("err", l[5:].strip()))
            elif l.startswith("warning"):
                out.append(("warn", l[7:].strip()))
        return out

    def _check_setup(self, _):
        self.r_out.clear_output()
        if not self._need_project(self.r_out):
            return
        if not nb._read_rows(self.pdir):
            return _msg(self.r_out, "Add some files first (tab 2).", "err")
        P, _ = self._quiet(self._yaml)
        ok, text = self._run_cli(nb.preview, P)
        found = self._preflight_html(text)
        for kind, t in found:
            _msg(self.r_out, html.escape(t), kind)
        if not ok and not found:      # unexpected failure: show it rather than nothing
            _msg(self.r_out, "Something went wrong while checking. Details:<pre style='white-space:pre-wrap'>%s</pre>"
                 % html.escape(text.strip()[-1500:]), "err")
        if "only CHECK the reads" in text:
            _msg(self.r_out, "Some samples have no adapter set, or their adapter set has no adapters yet, so only "
                             "<b>Check my reads</b> is possible for now. Fix this in tab 3.", "warn")
        if ok:
            _msg(self.r_out, "Setup looks fine. Next: <b>2 · Check my reads</b>.", "ok")

    def _check_reads(self, _):
        self.r_out.clear_output()
        if not self._need_project(self.r_out):
            return
        P, _ = self._quiet(self._yaml)
        ok, text = self._run_cli(nb.run_check, P)
        if ok:
            self._remember("check_setup")
            _msg(self.r_out, "Read check submitted. It takes a few minutes: click <b>Refresh status</b>.", "ok")
        else:
            for kind, t in self._preflight_html(text) or [("err", text[-800:])]:
                _msg(self.r_out, html.escape(t), kind)

    def _run_all(self, _):
        self.r_out.clear_output()
        if not self._need_project(self.r_out):
            return
        P, _ = self._quiet(self._yaml)
        ok, text = self._run_cli(nb.run_all, P)
        if ok:
            self._remember("check_setup")
        if ok and "only CHECK" not in text:
            self._remember("run_setup")
            _msg(self.r_out, "Full run submitted for %d sample(s). Click <b>Refresh status</b> to follow it."
                 % len(nb._read_rows(self.pdir)), "ok")
        elif ok:
            _msg(self.r_out, "Some samples have no adapter set, or no adapters yet, so only the read check was submitted. "
                             "Fix this in tab 3 (use the suggested adapters if needed), then start the full run again.", "warn")
        else:
            for kind, t in self._preflight_html(text) or [("err", text[-800:])]:
                _msg(self.r_out, html.escape(t), kind)

    def _status(self, _):
        self.r_out.clear_output()
        if not self._need_project(self.r_out):
            return
        w = os.path.join(self.pdir, "ngsflow_out")
        _, text = self._quiet(nb.status, os.path.join(self.pdir, "project.yaml"))
        with self.r_out:
            display(HTML("<pre style='font-size:12px;margin:4px 0'>%s</pre>" % html.escape(text)))
        ck = os.path.join(w, "check", "check.json")
        if os.path.exists(ck):
            self._show_check(json.load(open(ck)), os.path.getmtime(ck))
        if os.path.exists(os.path.join(w, "report.html")):
            _msg(self.r_out, "Results are ready: open tab <b>5 · Results</b>.", "ok")

    def _show_check(self, rep, mtime):
        import time
        rows = []
        for r in rep["samples"]:
            sug = lambda k: (r.get(k) or {}).get("sequence", "—") if isinstance(r.get(k), dict) else (r.get(k) or "—")
            lib = sum(v for k, v in r.items() if k.endswith("_match_pct"))
            rows.append("<tr><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td style='font-family:monospace'>%s</td>"
                        "<td style='font-family:monospace'>%s</td></tr>" % (
                            html.escape(r["sample"]), html.escape(r.get("adapter_set", "")),
                            "%s%%" % r["merge_pct"] if r.get("merge_pct") is not None else "—",
                            "%s%%" % r["flank_found_pct"] if r.get("flank_found_pct") is not None else "—",
                            "%.1f%%" % lib if any(k.endswith("_match_pct") for k in r) else "—",
                            html.escape(str(sug("suggested_5p_flank"))), html.escape(str(sug("suggested_3p_flank")))))
        verdict = {"pass": ("ok", "Read check passed: safe to start the full run."),
                   "fail": ("err", "Read check found problems (below). Fix them in tab 3 and check again."),
                   "suggest": ("warn", "No flanks yet: copy the suggested flanks into tab 3, save, and check again.")}[rep["verdict"]]
        _msg(self.r_out, "<b>Read check</b> (%s). %s" % (time.strftime("%d %b %H:%M", time.localtime(mtime)), verdict[1]), verdict[0])
        with self.r_out:
            display(HTML("<table style='font-size:13px;border-collapse:collapse' cellpadding=4><tr style='text-align:left'>"
                         "<th>sample</th><th>adapter set</th><th>pairs merged</th><th>flanks found</th><th>library match</th>"
                         "<th>suggested 5′ flank</th><th>suggested 3′ flank</th></tr>%s</table>" % "".join(rows)))
        for p in rep["problems"]:
            _msg(self.r_out, html.escape(p), "err")

    # ================================================================ 5. results
    def _report(self, _):
        self.x_out.clear_output()
        if not self._need_project(self.x_out):
            return
        p = os.path.join(self.pdir, "ngsflow_out", "report.html")
        if not os.path.exists(p):
            return _msg(self.x_out, "No results yet. Start the full run (tab 4) and wait until it has finished.", "warn")
        with self.x_out:
            display(HTML(open(p).read()))

    def _enrichment(self, _):
        self.x_out.clear_output()
        if not self._need_project(self.x_out):
            return
        P = os.path.join(self.pdir, "project.yaml")
        if not os.path.exists(os.path.join(self.pdir, "ngsflow_out", "count_matrix.csv")):
            return _msg(self.x_out, "No counts yet. Start the full run (tab 4) and wait until it has finished.", "warn")
        sel = [x for x in self.x_sel.selected() if x != self.x_input.value]
        if not self.x_input.value:
            return _msg(self.x_out, "Choose the sample to compare against.", "err")
        if not sel:
            return _msg(self.x_out, "Tick at least one sample to compare (other than the reference).", "err")
        ok, text = self._quiet(nb.run_enrichment, P, self.x_input.value, sel, self.x_min.value)
        if ok:
            _msg(self.x_out, "Enrichment job submitted (%d samples vs %s). Click <b>Show enrichment results</b> in a minute or two."
                 % (len(sel), html.escape(self.x_input.value)), "ok")
        else:
            _msg(self.x_out, html.escape(text[-600:]), "err")

    def _show_enrichment(self, _):
        self.x_out.clear_output()
        if not self._need_project(self.x_out):
            return
        state, info = nb.enrichment_result(os.path.join(self.pdir, "project.yaml"))
        if state == "none":
            return _msg(self.x_out, "No enrichment computed yet: choose samples and click <b>Compute enrichment</b>.", "warn")
        if state == "running":
            return _msg(self.x_out, "Still running (job %s). Try again in a minute." % info["job"], "info")
        if state == "failed":
            return _msg(self.x_out, "The enrichment job failed. Last lines of its log:<pre>%s</pre>" % html.escape(info.get("error", "")), "err")
        import pandas as pd
        from IPython.display import Image
        top = pd.read_csv(info["top"], index_col=0)
        _msg(self.x_out, "Full table (all variants): <code>%s</code>" % html.escape(info["csv"]), "ok")
        with self.x_out:
            display(Image(filename=info["png"]))
            cols = [c for c in ["design", "mean", "input_reads"] if c in top.columns] + [c for c in top.columns if c not in ("design", "mean", "input_reads")]
            display(HTML("<b>Top 25 variants by mean log2 enrichment</b>"))
            display(top[cols].head(25).round(2))


_OPEN = []   # keep a reference so the form stays alive without printing anything


def app(project_dir=None):
    """Show the ngsflow app. Optionally open an existing project folder straight away."""
    a = App(project_dir)
    display(a.ui)
    _OPEN.append(a)
