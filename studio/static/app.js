/* cDNA Display NGS Studio: the wizard. Plain JavaScript, no build step, nothing loaded from outside Quest. */
"use strict";

const STEPS = [
  ["welcome", "Welcome"], ["data", "Find your data"], ["experiment", "Describe your experiment"], ["quality", "Check read quality"],
  ["settings", "Choose settings"], ["review", "Review and run"], ["progress", "Watch progress"], ["results", "Explore results"]];
const S = { step: "welcome", project: null, home: null, timer: null, leave: null };
const $ = (id) => document.getElementById(id);

/* ---------- small helpers ---------- */
function h(tag, attrs, ...kids) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (v === false || v == null) continue;
    if (k === "class") e.className = v;
    else if (k.startsWith("on")) e.addEventListener(k.slice(2), v);
    else if (k === "value") e.value = v;
    else if (k === "checked" || k === "disabled" || k === "selected" || k === "hidden" || k === "open") e[k] = !!v;
    else e.setAttribute(k, v === true ? "" : v);
  }
  for (const kid of kids.flat()) if (kid != null && kid !== false) e.append(kid.nodeType ? kid : document.createTextNode(String(kid)));
  return e;
}
function mount(el, ...kids) { el.replaceChildren(...kids.flat(Infinity).filter((k) => k != null && k !== false)); }
const fmt = (n) => Number(n).toLocaleString("en-US");
const mb = (b) => (b / 1e6 >= 1000 ? (b / 1e9).toFixed(2) + " GB" : (b / 1e6).toFixed(1) + " MB");
let uid = 0;
function field(label, input, hint) {
  const id = input.id || (input.id = "f" + (++uid));
  return h("div", { class: "field" }, h("label", { for: id }, label), input, hint ? h("span", { class: "small muted" }, hint) : null);
}
function toast(text, bad) {
  const t = $("toast"); t.textContent = text; t.className = "toast" + (bad ? " bad" : ""); t.hidden = false;
  clearTimeout(toast.t); toast.t = setTimeout(() => { t.hidden = true; }, bad ? 9000 : 4000);
}
async function api(action, body) {
  const r = await fetch("/api/do/" + action, { method: "POST", headers: { "Content-Type": "application/json", "x-ngs-studio": "1" }, body: JSON.stringify(body || {}) });
  let j = null;
  try { j = await r.json(); } catch (e) { /* not JSON */ }
  if (!r.ok || !j || !j.ok) throw new Error((j && j.error) || (r.status === 403 ? "This page lost its session. Open the link from ngs-studio again." : "The tool didn't answer. Try again."));
  if (j.project) S.project = j.project;
  return j.result;
}
const papi = (action, body) => api(action, Object.assign({ dir: S.project.dir }, body || {}));
async function attempt(fn, okText) {            // run an action, show errors in plain words
  try { const r = await fn(); if (okText) toast(okText); return r; } catch (e) { toast(e.message, true); return undefined; }
}
function stopTimer() { if (S.timer) { clearInterval(S.timer); S.timer = null; } }

/* ---------- navigation ---------- */
function stepState() {
  const p = S.project;
  if (!p) return {};
  const used = p.samples.filter((s) => s.use);
  return {
    welcome: true, data: used.length > 0,
    experiment: p.libraries.length > 0 && used.length > 0 && used.every((s) => s.library),
    quality: p.has_check, settings: true, review: p.runs.length > 0, progress: p.runs.length > 0, results: p.runs.length > 0 };
}
function drawSteps() {
  const done = stepState(), nav = $("steps");
  nav.replaceChildren(...STEPS.map(([key, label], i) => h("button", {
    type: "button", class: done[key] && key !== S.step ? "done" : "", "aria-current": key === S.step ? "step" : null,
    disabled: !S.project && key !== "welcome", onclick: () => go(key) }, (i + 1) + " " + label)));
}
async function go(step) {
  if (S.leave) { const ok = await S.leave(); if (ok === false) return; }
  S.leave = null; stopTimer();
  S.step = step; drawSteps();
  const main = $("main");
  mount(main, h("p", { class: "muted" }, "Loading…"));
  try { await SCREENS[step](main); } catch (e) { mount(main, h("div", { class: "note bad" }, e.message)); }
  main.focus({ preventScroll: true }); window.scrollTo(0, 0);
}
function navRow(back, next, nextLabel) {
  return h("div", { class: "nav" },
    back ? h("button", { type: "button", class: "btn light", onclick: () => go(back) }, "Back") : h("span"),
    next ? h("button", { type: "button", class: "btn", onclick: () => go(next) }, nextLabel) : null);
}

function pipelineCards(stages) {            // PEAR -> cutadapt -> seqkit -> matching counts, each with its objective
  return h("ol", { class: "pipeline" }, stages.map((x, i) => h("li", {},
    h("div", { class: "row" }, h("span", { class: "stepdot done", "aria-hidden": "true" }, i + 1), h("span", { class: "pill amber" }, x.tool)),
    h("h3", {}, x.title), h("p", { class: "small" }, x.objective),
    h("p", { class: "small muted" }, h("b", {}, "You get: "), x.result))));
}

/* ---------- 1 welcome ---------- */
async function welcome(main) {
  const home = S.home = await api("projects");
  const name = h("input", { type: "text", placeholder: "e.g. round3_selection" });
  const acct = h("select", {}, home.accounts.map((a) => h("option", { value: a, selected: a === home.account }, a)));
  const create = async () => {
    const p = await attempt(() => api("create", { name: name.value, account: acct.value }));
    if (p) { S.project = p; go("data"); }
  };
  const base = h("input", { type: "text", class: "mono grow", value: home.base });
  mount(main, 
    h("div", {}, h("h1", {}, "Hello! Let's turn reads into results."),
      h("p", { class: "muted" }, "Eight short steps take you from sequencing files to counts, plots and a report. No commands to type.")),
    h("section", { class: "card" }, h("h2", {}, "Start a new project"),
      h("div", { class: "grid2" }, field("Project name", name), field("Allocation to charge", acct, "Only your own allocations are listed.")),
      h("div", { class: "row" }, h("button", { type: "button", class: "btn", onclick: create }, "Create project"))),
    h("section", { class: "card" }, h("h2", {}, "Or pick up where you left off"),
      home.projects.length ? home.projects.map((p) => h("button", {
        type: "button", class: "btn light", style: "justify-content:space-between;width:100%",
        onclick: async () => { const r = await attempt(() => api("open", { dir: p.dir })); if (r !== undefined || S.project) go(S.project.runs.length ? "results" : "data"); } },
        h("span", {}, p.name), h("span", { class: "small" }, p.samples + " samples · " + p.runs + " run" + (p.runs === 1 ? "" : "s") + " · " + (p.created || ""))))
        : h("p", { class: "muted" }, "No projects yet.")),
    h("section", { class: "card" }, h("h2", {}, "Where projects are saved"),
      h("p", { class: "small muted" }, "Each project is a folder here, and every run you start is kept inside it with its settings and results. Your raw sequencing files are only read, never moved or changed."),
      h("div", { class: "row" }, base, h("button", { type: "button", class: "btn light", onclick: async () => {
        const r = await attempt(() => api("set_base", { path: base.value }), "Saved. New projects will go there."); if (r) base.value = r.base; } }, "Change"))));
}

/* ---------- 2 data ---------- */
async function data(main) {
  const p = S.project;
  const folder = h("input", { type: "text", class: "mono grow", placeholder: "/projects/p30802/yourname/fastq_folder" });
  const picker = pathPicker(folder, false);
  const browser = picker.box;
  const add = async () => { const r = await attempt(() => papi("add_files", { folder: folder.value })); if (r) { toast("Added " + r.added + " sample(s)" + (r.skipped ? ", " + r.skipped + " already there." : ".")); go("data"); } };
  const rows = p.samples.map((s) => ({ s, use: h("input", { type: "checkbox", checked: s.use, "aria-label": "Use sample " + s.name }),
    name: h("input", { type: "text", value: s.name, "aria-label": "Name for " + s.id }), group: h("input", { type: "text", value: s.group || "", "aria-label": "Group for " + s.id }) }));
  const collect = () => rows.map((r) => ({ id: r.s.id, name: r.name.value, group: r.group.value, use: r.use.checked }));
  const saveTable = async () => { try { await papi("set_samples", { samples: collect() }); return true; } catch (e) { toast(e.message, true); return false; } };
  S.leave = () => (rows.length ? saveTable() : true);
  const upload = h("input", { type: "file", accept: ".csv,text/csv", hidden: true, onchange: async () => {
    const f = upload.files[0]; if (!f) return;
    const text = await f.text();
    const r = await attempt(() => papi("samples_import", { text }));
    if (r) { S.leave = null; toast("Updated " + r.updated + " sample(s)" + (r.unknown.length ? ". Not in this project: " + r.unknown.slice(0, 4).join(", ") : ".")); go("data"); } } });
  const missing = p.samples.filter((s) => s.missing);
  mount(main, 
    h("div", {}, h("h1", {}, "Where are your sequencing files?"), h("p", { class: "muted" }, "Pick the folder. I'll find the read files, pair them up and list one sample per pair.")),
    h("section", { class: "card" },
      field("Folder", h("div", { class: "row" }, folder,
        picker.button,
        h("button", { type: "button", class: "btn", onclick: add }, "Add files")),
        "A path starts with / and names every folder down to the one holding your files, for example /projects/p30802/yourname/fastq_folder. Not sure? Click Browse, open folders until you see \"paired sample(s) in this folder\", then click Add files."),
      browser,
      p.samples.length ? h("div", { class: "row" }, h("span", { class: "pill" }, p.samples.length + " samples"),
        h("span", { class: "pill" }, mb(p.samples.reduce((a, s) => a + s.bytes, 0)))) : null),
    p.samples.length ? h("section", { class: "card" },
      h("div", { class: "row between" }, h("h2", {}, "Samples"),
        h("div", { class: "row" },
          h("button", { type: "button", class: "btn light small", onclick: () => rows.forEach((r) => { r.use.checked = true; }) }, "Select all"),
          h("button", { type: "button", class: "btn light small", onclick: () => rows.forEach((r) => { r.use.checked = false; }) }, "Deselect all"))),
      h("p", { class: "small muted" }, h("b", {}, "Name"), ": what this sample is called in every table, plot and file name. Letters, digits, _ . - only."),
      h("p", { class: "small muted" }, h("b", {}, "Group"), " (optional): a label that puts samples together in plots, with a dividing line between groups. For example TP and SV, or Round1 and Round2. Leave it empty if you don't need groups."),
      h("p", { class: "small muted" }, "Type them here, or download the table, fill in the name and group columns in Excel, and upload it. Leave the file_sample column exactly as it is: it tells me which files each row belongs to."),
      h("div", { class: "row" },
        h("a", { class: "btn light small", href: "/api/samples.csv?dir=" + encodeURIComponent(p.dir), download: "samples.csv" }, "Download table (CSV)"),
        h("button", { type: "button", class: "btn light small", onclick: () => upload.click() }, "Upload filled-in CSV"), upload),
      h("div", { class: "scroll" }, h("table", {},
        h("thead", {}, h("tr", {}, ["Use", "Name", "Group", "From files", "Size", ""].map((t) => h("th", { scope: "col" }, t)))),
        h("tbody", {}, rows.map((r) => h("tr", {}, h("td", {}, r.use), h("td", {}, r.name), h("td", {}, r.group),
          h("td", { class: "mono" }, r.s.id), h("td", {}, mb(r.s.bytes)),
          h("td", {}, h("button", { type: "button", class: "btn light small", "aria-label": "Remove " + r.s.name,
            onclick: async () => { S.leave = null; await attempt(() => papi("remove_sample", { id: r.s.id })); go("data"); } }, "Remove"))))))),
      h("details", {}, h("summary", {}, "I moved my raw files"),
        h("p", { class: "small muted" }, "Results and history stay as they are. To run again, tell me the folder the files are in now."),
        (() => { const nf = h("input", { type: "text", class: "mono grow", placeholder: "/new/folder" });
          return h("div", { class: "row" }, nf, h("button", { type: "button", class: "btn light", onclick: async () => {
            const r = await attempt(() => papi("relink", { folder: nf.value }));
            if (r) toast("Found " + r.relinked + " sample(s) there" + (r.still_missing.length ? "; still missing: " + r.still_missing.slice(0, 5).join(", ") : ".")); } }, "Find them there")); })())) : null,
    navRow("welcome", p.samples.length ? "experiment" : null, "Next: describe your experiment"));
  void missing;
}

/* ---------- 3 experiment ---------- */
const PATH_HELP = "A path starts with / and names every folder down to the file, for example /projects/p30802/yourname/library.csv. Not sure? Click Browse and pick it.";
function pathPicker(input, wantFiles, onPick) {      // a small folder/file browser under a path box
  const box = h("div", { class: "browser", hidden: true });
  const show = async (path) => {
    const r = await attempt(() => api("browse", { path, files: wantFiles }));
    if (!r) return;
    box.hidden = false;
    mount(box,
      h("p", { class: "small muted" }, r.path ? r.path : "Your spaces (pick one to look inside):"),
      r.parent ? h("button", { type: "button", onclick: () => show(r.parent) }, "↑ up one folder") : (r.path ? h("button", { type: "button", onclick: () => show(null) }, "↑ all my spaces") : null),
      r.dirs.map((d) => h("button", { type: "button", onclick: () => show(d.path) }, "› " + d.name)),
      (r.files || []).map((f) => h("button", { type: "button", style: "color:var(--amber)", onclick: () => { input.value = f.path; box.hidden = true; if (onPick) onPick(); } }, f.name)),
      wantFiles && r.path && !(r.files || []).length ? h("p", { class: "small muted" }, "No CSV files directly in this folder.") : null,
      !wantFiles && r.path ? h("p", { class: "small muted" }, r.pairs ? r.pairs + " paired sample(s) in this folder." : "No paired FASTQ files directly in this folder.") : null);
    if (!wantFiles && r.path) input.value = r.path;
  };
  const start = () => { const v = input.value.trim(); show(v && v.startsWith("/") ? v : null); };
  return { box, button: h("button", { type: "button", class: "btn light", onclick: start }, "Browse") };
}

async function experiment(main) {
  const p = S.project;
  const assign = {};                                   // sample id -> library id (exactly one)
  p.samples.forEach((s) => { assign[s.id] = s.library; });
  const libForms = p.libraries.map((l) => ({ l, name: h("input", { type: "text", value: l.name }), mode: l.own.mode,
    start: h("input", { type: "text", class: "mono", value: l.own.start }), end: h("input", { type: "text", class: "mono", value: l.own.end }) }));
  const save = async () => {
    try {
      for (const f of libForms) await papi("set_library", { library_id: f.l.id, name: f.name.value, own: { mode: f.mode, start: f.start.value, end: f.end.value } });
      if (p.samples.length) await papi("set_samples", { samples: p.samples.map((s) => ({ id: s.id, library: assign[s.id] || null })) });
      return true;
    } catch (e) { toast(e.message, true); return false; }
  };
  S.leave = save;
  const redraw = async () => { if (await save()) { S.leave = null; go("experiment"); } };

  /* one card per library */
  const libCards = libForms.map((f) => {
    const l = f.l;
    const detect = async () => {
      const r = await attempt(() => papi("library_detect", { library_id: l.id }));
      if (!r) return;
      if (r.found) { f.start.value = r.start; f.end.value = r.end; f.mode = "have"; }
      toast(r.message, !r.found);
    };
    const radio = (value, title, body) => h("div", { class: "choice" + (f.mode === value ? " on" : "") },
      h("label", {}, h("input", { type: "radio", name: "own-" + l.id, checked: f.mode === value, onchange: () => { f.mode = value; redraw(); } }), title), body);
    return h("section", { class: "card" },
      h("div", { class: "row between" }, field("Library name", f.name),
        h("button", { type: "button", class: "btn light small", onclick: async () => { S.leave = null; await attempt(() => papi("library_remove", { library_id: l.id })); go("experiment"); } }, "Remove library")),
      l.files.map((x) => h("div", { class: "sub" }, h("div", { class: "row between" }, h("span", { class: "mono" }, x.file),
        h("span", { class: "row" }, h("span", { class: "small muted" }, fmt(x.n) + " sequences"),
          h("button", { type: "button", class: "btn light small", "aria-label": "Remove " + x.file,
            onclick: async () => { S.leave = null; await attempt(() => papi("library_remove", { library_id: l.id, path: x.path })); go("experiment"); } }, "Remove"))),
        x.warnings.map((w) => h("div", { class: "note warn" }, w)))),
      h("fieldset", {}, h("legend", {}, "Do the sequences in this library's file(s) include adapters?"),
        h("p", { class: "small muted" }, "This is about the library file itself: many library files list each sequence with a constant piece at the start and at the end. Those pieces are removed so that only the part you care about is compared with your reads."),
        radio("have", "Yes, they have adapters", f.mode === "have" ? h("div", { class: "field" },
          h("div", { class: "row" }, h("button", { type: "button", class: "btn", onclick: detect }, "Detect them for me"), h("span", { class: "small muted" }, "or type them in")),
          h("div", { class: "grid2" }, field("Start of every sequence (cut from the front)", f.start), field("End of every sequence (cut from the back)", f.end))) : null),
        radio("none", "No, the file has only the sequences themselves", f.mode === "none" ? h("p", { class: "small muted" }, "Each sequence is used exactly as it is in the file.") : null)));
  });

  /* add a library file */
  const path = h("input", { type: "text", class: "mono grow", placeholder: "/projects/p30802/yourname/library.csv" });
  const seqCol = h("select", { disabled: true }), idCol = h("select", { disabled: true });
  const into = h("select", {}, h("option", { value: "" }, "A new library"), p.libraries.map((l) => h("option", { value: l.id }, "Add to " + l.name)));
  const libName = h("input", { type: "text", placeholder: "e.g. Lib2 (optional)" });
  const addBtn = h("button", { type: "button", class: "btn", disabled: true }, "Add this file");
  const look = async () => {
    const r = await attempt(() => api("library_look", { path: path.value }));
    if (!r) return;
    const opt = (c) => h("option", { value: JSON.stringify(c.value) }, c.label + (c.example ? "  (" + c.example + "…)" : ""));
    mount(seqCol, r.columns.map(opt)); seqCol.value = JSON.stringify(r.seq_col); seqCol.disabled = false;
    mount(idCol, h("option", { value: "null" }, "None"), r.columns.map(opt)); idCol.value = JSON.stringify(r.id_col); idCol.disabled = false;
    addBtn.disabled = false;
    toast("I picked the column that looks like DNA. Change it if needed, then click Add this file.");
  };
  const picker = pathPicker(path, true, look);
  addBtn.addEventListener("click", async () => {
    addBtn.disabled = true; toast("Reading the library file…");
    if (!(await save())) { addBtn.disabled = false; return; }
    const ok = await attempt(() => papi("library_add", { path: path.value, seq_col: JSON.parse(seqCol.value), id_col: JSON.parse(idCol.value), library_id: into.value || null, name: libName.value }));
    if (ok !== undefined) { S.leave = null; go("experiment"); } else addBtn.disabled = false;
  });
  const addCard = h("section", { class: "card" }, h("h2", {}, p.libraries.length ? "Add another library file" : "Add your library file"),
    h("p", { class: "small muted" }, "A library is the list of sequences you put in. It can be one file or several (for example two halves of one pool). Only reads that exactly match a library sequence are counted."),
    field("Library file (CSV)", h("div", { class: "row" }, path, picker.button, h("button", { type: "button", class: "btn light", onclick: look }, "Look at file")), PATH_HELP),
    picker.box,
    h("div", { class: "grid2" }, field("Column with the DNA sequence", seqCol), field("Column with the sequence name", idCol)),
    h("div", { class: "grid2" }, field("This file belongs to", into), field("Name for a new library", libName)),
    h("div", { class: "row" }, addBtn));

  /* samples per library */
  const used = p.samples.filter((s) => s.use);
  let secC = null;
  if (p.libraries.length > 1) {
    const boxes = [];
    const refresh = () => boxes.forEach((b) => {
      const mine = assign[b.s.id] === b.lib, other = assign[b.s.id] && !mine;
      b.box.checked = mine; b.box.disabled = !!other; b.chip.className = "chip" + (other ? " locked" : "");
      b.note.textContent = other ? "in " + p.libraries.find((l) => l.id === assign[b.s.id]).name : "";
    });
    secC = h("section", { class: "card" }, h("h2", {}, "Which samples go with which library?"),
      h("p", { class: "small muted" }, "Tick the samples that belong to each library. A sample can use only one library: once ticked, it is locked in the others. All of them run at the same time."),
      p.libraries.map((l) => h("fieldset", { class: "box" }, h("legend", {}, l.name),
        h("div", { class: "row" },
          h("button", { type: "button", class: "btn light small", onclick: () => { used.forEach((s) => { if (!assign[s.id]) assign[s.id] = l.id; }); refresh(); } }, "Select all"),
          h("button", { type: "button", class: "btn light small", onclick: () => { used.forEach((s) => { if (assign[s.id] === l.id) assign[s.id] = null; }); refresh(); } }, "Deselect all")),
        h("div", { class: "row" }, used.map((s) => {
          const box = h("input", { type: "checkbox", onchange: () => { assign[s.id] = box.checked ? l.id : null; refresh(); } });
          const note = h("span", { class: "small muted" });
          const chip = h("label", { class: "chip" }, box, s.name, note);
          boxes.push({ s, lib: l.id, box, chip, note });
          return chip; })))));
    refresh();
  } else if (p.libraries.length === 1) {
    used.forEach((s) => { assign[s.id] = p.libraries[0].id; });
    secC = h("section", { class: "card" }, h("h2", {}, "Samples"), h("p", {}, "All " + used.length + " samples use " + p.libraries[0].name + "."));
  }
  mount(main,
    h("div", {}, h("h1", {}, "Tell me about your library"), h("p", { class: "muted" }, "Which sequences did you put in, and which samples go with them?")),
    libCards, addCard, secC, navRow("data", "quality", "Next: check my reads"));
}

/* ---------- 4 quality ---------- */
async function quality(main) {
  const p = S.project, presets = await api("presets");
  const forms = p.libraries.map((l) => ({ l, five: h("input", { type: "text", class: "mono", value: l.adapters.five, placeholder: "leave empty if unknown" }),
    three: h("input", { type: "text", class: "mono", value: l.adapters.three, placeholder: "leave empty if unknown" }) }));
  const save = async () => {
    try { for (const f of forms) await papi("set_library", { library_id: f.l.id, adapters: { five: f.five.value, three: f.three.value } }); return true; }
    catch (e) { toast(e.message, true); return false; }
  };
  S.leave = save;
  const body = h("div", { class: "field" });
  const draw = async () => {
    const c = await papi("check_status");
    const kids = [];
    if (c.state === "none") kids.push(h("p", { class: "muted" }, "Not run yet."));
    else if (c.state === "running") kids.push(h("div", { class: "note" }, "The read check is in the queue or running. This page refreshes by itself every 30 seconds."));
    else {
      const v = c.verdict;
      if (c.stale) kids.push(h("div", { class: "note warn" }, "You changed the setup since this check. Run it again to be sure."));
      if (v === "pass") kids.push(h("div", { class: "note" }, h("b", {}, "Good to go. "), "Your reads fit the adapters and library you described."));
      if (v === "suggest") kids.push(h("div", { class: "note warn" }, h("b", {}, "No read adapters entered yet. "), "Below is what I see at the ends of your reads. Use them if they match your construct, then check again."));
      if (v === "fail") kids.push(h("div", { class: "note bad" }, h("b", {}, "Something doesn't fit. "), "See below, fix it, then check again."));
      (c.problems || []).forEach((t) => kids.push(h("div", { class: "note bad" }, t)));
      if (c.explain) kids.push(h("div", { class: "note bad" }, c.explain.text), c.explain.log ? h("details", {}, h("summary", {}, "Show the log"), h("pre", {}, c.explain.log)) : null);
      (c.samples || []).forEach((r) => {
        const s5 = r.suggested_5p_flank && r.suggested_5p_flank.sequence, s3 = r.suggested_3p_flank && r.suggested_3p_flank.sequence;
        const form = forms.find((f) => f.l.id === r.library_id);
        const metric = (label, value, orange) => h("div", { class: "field" }, h("span", { class: "small muted" }, label),
          h("span", { class: "num" }, value == null ? "—" : value + "%"),
          h("div", { class: "bar" + (orange ? " orange" : ""), role: "img", "aria-label": label + ": " + (value == null ? "not measured" : value + " percent") }, h("i", { style: "width:" + (value || 0) + "%" })));
        kids.push(h("div", { class: "sub" }, h("h3", {}, "Sample " + r.name + (r.library_name ? " (" + r.library_name + ")" : "")),
          h("div", { class: "grid3" }, metric("Read pairs merged (PEAR)", r.merge_pct), metric("Adapters found (cutadapt)", r.flank_found_pct), metric("Reads matching your library", r.library_pct, true)),
          (s5 || s3) ? h("div", { class: "row" }, h("span", { class: "small muted" }, "Seen at the read ends: "), h("span", { class: "mono" }, (s5 || "—") + " … " + (typeof s3 === "string" ? s3 : "—")),
            (form && s5 && typeof s3 === "string" && (form.five.value !== s5 || form.three.value !== s3)) ? h("button", { type: "button", class: "btn light small", onclick: () => {
              form.five.value = s5; form.three.value = s3; toast("Filled in for " + form.l.name + ". Check they match your construct, then run the check again."); } }, "Use these as the read adapters") : null) : null));
      });
    }
    mount(body, kids);
    drawSteps();
    return c;
  };
  const run = async () => { if (!(await save())) return; const r = await attempt(() => papi("check_start"), "Read check submitted. It usually takes a few minutes."); if (r) draw(); };
  mount(main,
    h("div", {}, h("h1", {}, "A quick taste test of your reads"), h("p", { class: "muted" }, "Before spending time on every sample, I try 20,000 reads from a few of them: do the pairs merge, are the adapters there, do the reads match your library?")),
    h("section", { class: "card" }, h("h2", {}, "Adapters to trim from the reads"),
      h("p", { class: "small muted" }, "These are the constant pieces on either side of your sequence in the sequencing reads. A program called cutadapt cuts them off. They can be different from the adapters inside your library file, and different for each library. Don't know them? Leave them empty and run the check: it shows what your reads start and end with."),
      forms.length ? forms.map((f) => h("div", { class: "sub" }, h("h3", {}, f.l.name),
        h("div", { class: "row", role: "group", "aria-label": "Fill in from a saved set" }, h("span", { class: "small muted" }, "Fill in from:"),
          presets.map((x) => h("button", { type: "button", class: "btn light small", onclick: () => { f.five.value = x.five; f.three.value = x.three; } }, x.label))),
        h("div", { class: "grid2" }, field("5′ adapter (before your sequence)", f.five), field("3′ adapter (after your sequence)", f.three))))
        : h("div", { class: "note warn" }, "Add a library first (step 3).")),
    h("section", { class: "card" }, h("h2", {}, "Read check"), h("div", { class: "row" },
      h("button", { type: "button", class: "btn", onclick: run }, p.has_check ? "Check my reads again" : "Check my reads"),
      h("button", { type: "button", class: "btn light", onclick: draw }, "Refresh")), body),
    navRow("experiment", "settings", "Next: choose settings"));
  await draw();
  S.timer = setInterval(() => { if (!document.hidden) draw().catch(() => {}); }, 30000);
}

/* ---------- 5 settings ---------- */
async function settings(main) {
  const p = S.project, a = p.adapters, v = p.advanced;
  const mode = h("select", {}, Object.entries(p.modes).map(([k, t]) => h("option", { value: k, selected: a.mode === k }, t)));
  const either = h("input", { type: "checkbox", checked: a.either }), keep = h("input", { type: "checkbox", checked: !v.keep_intermediate });
  const num = (key, extra) => h("input", Object.assign({ type: "number", min: "0", value: v[key] }, extra || {}));
  const txt = (key, ph) => h("input", { type: "text", class: "mono", value: v[key], placeholder: ph, spellcheck: "false" });
  const f = { error_rate: num("error_rate", { step: "0.05", max: "0.3" }), read_trim_start: num("read_trim_start"), read_trim_end: num("read_trim_end"),
    pear_min_overlap: num("pear_min_overlap", { min: "1" }), pear_min_length: num("pear_min_length"), pear_max_length: num("pear_max_length"),
    pear_quality: num("pear_quality"), pear_extra: txt("pear_extra", "none"),
    pear_pvalue: h("select", {}, ["0.0001", "0.001", "0.01", "0.05", "1"].map((x) => h("option", { value: x, selected: Number(x) === Number(v.pear_pvalue) }, x === "1" ? "1 (test off)" : x))),
    cut_min_overlap: num("cut_min_overlap", { min: "1", placeholder: "automatic" }), cut_min_length: num("cut_min_length"), cut_max_length: num("cut_max_length"),
    cut_quality: num("cut_quality"), cut_extra: txt("cut_extra", "none") };
  const discard = h("input", { type: "checkbox", checked: v.cut_discard });
  S.leave = async () => { try { const adv = { keep_intermediate: !keep.checked, cut_discard: discard.checked };
    Object.keys(f).forEach((k) => { adv[k] = f[k].value; });
    await papi("settings", { adapters: { mode: mode.value, either: either.checked }, advanced: adv }); return true; } catch (e) { toast(e.message, true); return false; } };
  mount(main,
    h("div", {}, h("h1", {}, "Settings: the standard recipe works for most runs"), h("p", { class: "muted" }, "Change something only if you have a reason to.")),
    h("section", { class: "card" }, h("h2", {}, "What will happen"),
      field("How to handle read pairs", mode, "If the read check showed that few pairs merge, choose the option for reads that don't overlap."),
      h("label", { class: "row" }, either, "Reads can come from either strand"),
      h("label", { class: "row" }, keep, "Delete large temporary files after a successful run")),
    h("details", { class: "card" }, h("summary", {}, "Advanced settings (for experts)"),
      h("p", { class: "small muted" }, "These are the options of the two programs. The values shown are the lab's standard ones. The exact commands are shown on the next page before anything runs."),
      h("h3", {}, "PEAR: joining each read pair"),
      h("div", { class: "grid3" },
        field("Minimum overlap (-v)", f.pear_min_overlap, "Letters the two reads must share. Standard: 10"),
        field("Shortest joined read to keep (-n)", f.pear_min_length, "Standard: 50"),
        field("Longest joined read to keep (-m)", f.pear_max_length, "0 = no limit"),
        field("Quality trimming (-q)", f.pear_quality, "Cut a read where two letters in a row score below this. 0 = off"),
        field("Statistical test p-value (-p)", f.pear_pvalue, "Standard: 0.01"),
        field("Extra PEAR options", f.pear_extra, "Typed exactly as on the command line")),
      h("h3", {}, "cutadapt: cutting off the adapters"),
      h("div", { class: "grid3" },
        field("Allowed adapter mismatch (-e)", f.error_rate, "0.2 = two wrong letters in ten. Standard: 0.2"),
        field("Minimum adapter overlap (-O)", f.cut_min_overlap, "Empty = automatic (adapter length minus 2)"),
        field("Quality trimming (-q)", f.cut_quality, "0 = off"),
        field("Shortest read to keep (-m)", f.cut_min_length, "0 = no limit"),
        field("Longest read to keep (-M)", f.cut_max_length, "0 = no limit"),
        field("Extra cutadapt options", f.cut_extra, "Typed exactly as on the command line")),
      h("label", { class: "row" }, discard, "Drop reads in which the adapters were not found (--discard-untrimmed). Standard: off, so percent matching is out of all joined reads"),
      h("h3", {}, "Before matching"),
      h("div", { class: "grid3" }, field("Extra letters off the read start", f.read_trim_start, "For a barcode or linker"), field("Extra letters off the read end", f.read_trim_end, "Usually 0"))),
    navRow("quality", "review", "Next: review and run"));
}

/* ---------- 6 review ---------- */
async function review(main) {
  const r = await papi("review");
  const out = h("div", { class: "field" });
  const tile = (label, big, small) => h("div", { class: "card" }, h("span", { class: "small muted" }, label), h("span", { class: "num" }, big), h("span", { class: "small" }, small));
  const run = async () => { const x = await attempt(() => papi("run_start"), "Your run is on its way."); if (x) go("progress"); };
  const showScripts = async () => { const s = await attempt(() => papi("scripts")); if (s) mount(out, s.map((j) => h("details", {}, h("summary", {}, "Job script: " + j.step), h("pre", {}, j.text)))); };
  mount(main, 
    h("div", {}, h("h1", {}, r.ready ? "Ready when you are" : "Almost there"), h("p", { class: "muted" }, "Here is everything that will happen when you press Run.")),
    r.problems.map((x) => h("div", { class: "note " + (x.level === "error" ? "bad" : "warn") }, x.text, " ",
      h("button", { type: "button", class: "btn light small", onclick: () => go(x.step) }, "Go there"))),
    h("div", { class: "grid3" }, tile("Samples", r.samples, r.files + " files, " + r.gigabytes + " GB"),
      tile("Where it runs", r.partition + " queue", "Allocation " + r.account), tile("Working time", "About " + r.minutes + " min", "Plus any wait in the queue")),
    h("section", { class: "card" }, h("h2", {}, "What will happen to your reads"),
      pipelineCards(r.stages),
      h("details", {}, h("summary", {}, "Show the exact commands"),
        h("p", { class: "small muted" }, "SAMPLE stands for each of your samples. Change these under Settings, Advanced settings."),
        r.commands.map((c) => h("div", { class: "sub" }, r.commands.length > 1 ? h("strong", {}, c.library) : null,
          c.lines.map((l) => [h("span", { class: "small muted" }, l.program), h("pre", {}, l.text)])))),
      h("details", {}, h("summary", {}, "The jobs behind it"),
        h("ol", { style: "margin:0;padding-left:22px;display:flex;flex-direction:column;gap:6px" }, r.plan.map((s) => h("li", {}, h("b", {}, s.label), s.per_sample ? " (one small job per sample)" : ""))),
        h("p", { class: "small muted" }, "Before these, a quick read check runs again as a safety gate. If it fails, nothing else starts.")),
      r.libraries.map((l) => h("p", { class: "small muted" }, l.name + ": " + l.samples + " sample(s), matched against " + l.files.join(" + ")))),
    h("section", { class: "card" }, h("h2", {}, "Where the results go"),
      h("p", { class: "mono" }, r.folder), h("p", { class: "small muted" }, "A new folder for this run, with its settings. Your raw files are not changed.")),
    out,
    h("div", { class: "nav" }, h("button", { type: "button", class: "btn light", onclick: () => go("settings") }, "Back"),
      h("div", { class: "row" }, h("button", { type: "button", class: "btn light", onclick: showScripts, disabled: !r.ready }, "Show the job scripts"),
        h("button", { type: "button", class: "btn big", onclick: run, disabled: !r.ready }, "Run"))));
}

/* ---------- 7 progress ---------- */
async function progress(main) {
  if (!S.project.runs.length) { mount(main, h("p", { class: "muted" }, "No run yet. Start one from Review and run."), navRow("review", null)); return; }
  const body = h("div", { class: "field" });
  const WORDS = { done: "Done", running: "Running", queued: "Waiting in the queue", failed: "Stopped", cancelled: "Cancelled", "not started": "Not started", "waiting for an earlier step": "Waiting" };
  const draw = async () => {
    const st = await papi("run_status");
    const kids = [h("section", { class: "card" }, st.steps.map((s, i) => {
      const pct = s.total ? Math.round(100 * s.done / s.total) : 0;
      const cls = s.state === "done" ? "done" : s.state === "failed" ? "bad" : (s.state === "running" || s.state === "queued") ? "run" : "";
      return h("div", { class: "row", style: "align-items:flex-start;flex-wrap:nowrap" }, h("span", { class: "stepdot " + cls, "aria-hidden": "true" }, i + 1),
        h("div", { class: "field", style: "flex:1" }, h("div", { class: "row between" }, h("b", {}, s.label), h("span", { class: "small" }, WORDS[s.state] || s.state)),
          h("div", { class: "bar" + (cls === "run" ? " orange" : ""), role: "img", "aria-label": s.label + ": " + (WORDS[s.state] || s.state) }, h("i", { style: "width:" + (s.state === "done" ? 100 : pct) + "%" })),
          s.total > 1 ? h("span", { class: "small muted" }, s.done + " of " + s.total + " samples") : null));
    }))];
    if (st.counting.length) kids.push(h("section", { class: "card" }, h("h2", {}, "Counting right now"), st.counting.map((c) => {
      const pct = c.total ? Math.round(100 * c.done / c.total) : 0;
      return h("div", { class: "field" }, h("div", { class: "row between small" }, h("b", {}, c.name), h("span", {}, fmt(c.done) + (c.total ? " of " + fmt(c.total) + " reads (" + pct + "%)" : " reads"))),
        h("div", { class: "bar orange", role: "img", "aria-label": c.name + ": " + pct + " percent counted" }, h("i", { style: "width:" + pct + "%" }))); })));
    if (st.explain) {
      const e = st.explain;
      const retry = (more, label) => h("button", { type: "button", class: "btn", onclick: async () => { const r = await attempt(() => papi("run_resume", { more }), "Trying again. Finished samples are kept."); if (r) draw(); } }, label);
      kids.push(h("section", { class: "card", style: "border:2px solid var(--bad)" }, h("h2", {}, e.label + " stopped"), h("p", {}, e.text),
        e.total > 1 ? h("p", { class: "small muted" }, e.done + " of " + e.total + " samples had finished. Only the rest are repeated.") : null,
        h("div", { class: "row" }, e.fix === "memory" ? retry("memory", "Retry with more memory") : e.fix === "time" ? retry("time", "Retry with more time") :
          e.fix === "settings" ? h("button", { type: "button", class: "btn", onclick: () => go("experiment") }, "Fix the setup") : retry(null, "Try again")),
        e.log ? h("details", {}, h("summary", {}, "Show the log (for whoever supports you)"), h("pre", {}, e.log), e.logfile ? h("p", { class: "small mono" }, e.logfile) : null) : null));
    }
    if (st.state === "done") kids.push(h("div", { class: "note" }, h("b", {}, "Finished. "), "Your results are ready."));
    const live = st.steps.some((s) => s.state === "running" || s.state === "queued");
    kids.push(h("div", { class: "nav" },
      live ? h("button", { type: "button", class: "btn danger", onclick: async () => { if (confirm("Cancel this run? Its jobs will be stopped.")) { await attempt(() => papi("run_cancel"), "The run was cancelled."); draw(); } } }, "Cancel this run") : h("span"),
      h("button", { type: "button", class: "btn", disabled: !st.report, onclick: () => go("results") }, st.report ? "See the results" : "Results appear here when ready")));
    mount(body, kids);
    if (!live) stopTimer();
  };
  mount(main, h("div", {}, h("h1", {}, "Your run"), h("p", { class: "muted" }, "You can close this page. The jobs keep going, and everything will be here when you come back.")), body);
  await draw();
  S.timer = setInterval(() => { if (!document.hidden) draw().catch(() => {}); }, 30000);
}

/* ---------- 8 results ---------- */
function tableView(runDir, name) {            // a searchable, sortable table read page by page from the server
  const st = { q: "", sort: null, desc: false, page: 0 };
  const box = h("div", { class: "field" });
  const search = h("input", { type: "text", placeholder: "Search this table", "aria-label": "Search " + name, style: "max-width:320px" });
  let timer = null;
  search.addEventListener("input", () => { clearTimeout(timer); timer = setTimeout(() => { st.q = search.value; st.page = 0; draw(); }, 350); });
  const body = h("div", { class: "scroll" }), foot = h("div", { class: "row between small" });
  const draw = async () => {
    const r = await attempt(() => papi("table", Object.assign({ run_dir: runDir, name }, st)));
    if (!r) return;
    mount(body, h("table", {},
      h("thead", {}, h("tr", {}, r.header.map((c) => h("th", { scope: "col" }, h("button", { type: "button", class: "thbtn",
        "aria-label": "Sort by " + c, onclick: () => { st.desc = st.sort === c ? !st.desc : false; st.sort = c; st.page = 0; draw(); } },
        c.replace(/_/g, " ") + (st.sort === c ? (st.desc ? " ▼" : " ▲") : "")))))),
      h("tbody", {}, r.rows.map((row) => h("tr", {}, row.map((c) => h("td", { class: c.length > 40 ? "mono" : "" }, c.length > 90 ? c.slice(0, 90) + "…" : c)))))));
    const pages = Math.max(1, Math.ceil(r.total / r.size));
    mount(foot, h("span", { class: "muted" }, fmt(r.total) + " row" + (r.total === 1 ? "" : "s") + " · page " + (r.page + 1) + " of " + fmt(pages)),
      h("span", { class: "row" },
        h("button", { type: "button", class: "btn light small", disabled: r.page === 0, onclick: () => { st.page--; draw(); } }, "Previous"),
        h("button", { type: "button", class: "btn light small", disabled: r.page + 1 >= pages, onclick: () => { st.page++; draw(); } }, "Next")));
  };
  mount(box, search, body, foot);
  draw();
  return box;
}

async function results(main) {
  const p = S.project;
  if (!p.runs.length) { mount(main, h("p", { class: "muted" }, "No results yet."), navRow("review", null)); return; }
  const runs = p.runs.slice().reverse();
  const pick = h("select", {}, runs.map((r) => h("option", { value: r.run_dir }, "Run from " + r.time + " · " + r.samples + " samples" + (r.rerun_of ? " · repeat of " + r.rerun_of : ""))));
  if (S.run && runs.some((r) => r.run_dir === S.run)) pick.value = S.run;
  const body = h("div", { class: "field", style: "gap:20px" });
  const file = (run, name, download) => "/api/file?dir=" + encodeURIComponent(p.dir) + "&run=" + encodeURIComponent(run) + "&name=" + encodeURIComponent(name) + (download ? "&download=1" : "");
  const dl = (run, name, label) => h("a", { class: "btn light small", href: file(run, name, true) }, label);
  const draw = async () => {
    S.run = pick.value;
    const r = await papi("results", { run_dir: pick.value });
    if (!r.ready) { mount(body, h("div", { class: "note warn" }, "This run has no reports yet. If it is still running, look at Watch progress.")); return; }
    const opener = (name) => { const holder = h("div"); let open = false;
      return [h("button", { type: "button", class: "btn light small", onclick: () => { open = !open; mount(holder, open ? tableView(r.run_dir, name) : null); } }, "Show the table"), holder]; };
    mount(body,
      h("section", { class: "card" }, h("div", { class: "row" },
        h("a", { class: "btn", href: file(r.run_dir, "run_report.html"), target: "_blank", rel: "noopener" }, "Open the run report"),
        dl(r.run_dir, "run_report.html", "Download the report"),
        r.has_run_json ? dl(r.run_dir, "run.json", "Download run.json") : null,
        r.has_run_json ? h("button", { type: "button", class: "btn light small", onclick: async () => {
          if (!confirm("Run again with exactly the same files and settings?")) return;
          const x = await attempt(() => papi("rerun", { run_dir: r.run_dir }), "The repeat run is on its way."); if (x) go("progress"); } }, "Run again, same settings") : null),
        h("p", { class: "mono" }, r.run_dir)),
      r.sections.map((sec) => { const t = sec.table ? opener(sec.table) : [];
        return h("section", { class: "card" }, h("h2", {}, sec.title), h("p", { class: "small muted" }, sec.lead),
          sec.plot ? h("img", { class: "plot", src: file(r.run_dir, sec.key + ".png"), alt: sec.title + " plot" }) : null,
          h("div", { class: "row" }, sec.plot ? dl(r.run_dir, sec.key + ".png", "PNG") : null, sec.plot ? dl(r.run_dir, sec.key + ".pdf", "PDF") : null,
            sec.table ? dl(r.run_dir, sec.table, "CSV") : null, t[0]), t[1]); }),
      h("section", { class: "card" }, h("h2", {}, "Combined counts"),
        h("p", { class: "small muted" }, "Your library table with one count column added per sample. Every library sequence is kept, in its original order; sequences with no reads show 0."),
        r.combined.length ? r.combined.map((f) => { const t = opener(f); return h("div", { class: "sub" }, h("div", { class: "row between" }, h("span", { class: "mono" }, f), h("span", { class: "row" }, dl(r.run_dir, f, "CSV"), t[0])), t[1]); })
          : h("p", { class: "muted" }, "Not available for this run.")),
      r.other_tables.length ? h("section", { class: "card" }, h("h2", {}, "More tables"),
        r.other_tables.map((f) => { const t = opener(f); return h("div", { class: "sub" }, h("div", { class: "row between" }, h("span", { class: "mono" }, f), h("span", { class: "row" }, dl(r.run_dir, f, "CSV"), t[0])), t[1]); })) : null,
      r.methods ? h("section", { class: "card" }, h("h2", {}, "Methods paragraph"),
        h("p", { class: "small muted" }, "Ready to paste into a paper or report. Check it against what you actually did."),
        (() => { const ta = h("textarea", { rows: "7", readonly: true, style: "width:100%;padding:12px;line-height:1.5", "aria-label": "Methods paragraph" }); ta.value = r.methods;
          return [ta, h("div", { class: "row" }, h("button", { type: "button", class: "btn light small", onclick: () => { ta.select(); navigator.clipboard && navigator.clipboard.writeText(ta.value); toast("Copied."); } }, "Copy"))]; })()) : null);
  };
  pick.addEventListener("change", () => draw().catch((e) => toast(e.message, true)));
  mount(main,
    h("div", {}, h("h1", {}, "Results"), h("p", { class: "muted" }, "Every run of this project keeps its settings and results. Pick one to look at.")),
    field("Run", pick), body, navRow("progress", null));
  await draw();
}

const SCREENS = { welcome, data, experiment, quality, settings, review, progress, results };

/* ---------- session bar ---------- */
function clock(s) { if (s == null) return "unknown"; const hh = Math.floor(s / 3600), m = Math.floor((s % 3600) / 60); return hh ? hh + " h " + m + " min" : m + " min"; }
async function session() {
  try {
    const r = await fetch("/api/session"); if (!r.ok) throw new Error();
    const s = await r.json();
    $("meta").textContent = (S.project ? S.project.name + " · " : "") + s.user + " · session time left: " + clock(s.seconds_left);
    $("warn").hidden = !s.warn;
    if (s.warn) $("warn").textContent = "This session ends in about " + clock(s.seconds_left) + ". Your analysis jobs are not affected: type ngs-studio again to reconnect.";
  } catch (e) { $("meta").textContent = "Lost connection to the session. If it has ended, type ngs-studio again."; }
}
$("stop").addEventListener("click", async () => {
  if (!confirm("Stop this session? Your analysis jobs keep running.")) return;
  await fetch("/api/stop", { method: "POST", headers: { "x-ngs-studio": "1" } });
  $("meta").textContent = "The session is closing. Your analysis jobs keep running."; $("stop").disabled = true;
});
fetch("/static/walkers.html").then((r) => r.text()).then((t) => { $("walkers").innerHTML = t; }).catch(() => {});   // our own bundled artwork
session(); setInterval(session, 30000);
go("welcome");
