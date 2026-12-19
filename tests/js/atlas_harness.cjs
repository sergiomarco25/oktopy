// Render every route of a built atlas page in jsdom and fail on any script error, empty page or dead control.
// Usage: NODE_PATH=<dir with jsdom> node tests/js/atlas_harness.cjs <atlas.html> [--max N] [--json out.json]
// The page script never runs on the cluster otherwise (no browser): 0.5.0 shipped an empty page this would have caught.
// Canvas is stubbed (jsdom has none) with a recorder, so UMAP drawing runs and its controls can be checked.
"use strict";
const fs = require("fs");
const {JSDOM, VirtualConsole} = require("jsdom");

const args = process.argv.slice(2);
const file = args[0];
const opt = k => { const i = args.indexOf(k); return i < 0 ? null : args[i + 1]; };
const MAX = +(opt("--max") || 40);  // routes per kind (claims, genes ...): enough to hit every branch, not all 1000
if (!file) { console.error("usage: atlas_harness.cjs <atlas.html> [--max N] [--json out.json]"); process.exit(2); }

const errors = [];
let currentRoute = "(load)";
const vc = new VirtualConsole();
vc.on("jsdomError", e => { if (!/Not implemented/.test(String(e.message))) errors.push({route: currentRoute, error: String(e.stack || e.message).split("\n").slice(0, 4).join(" | ")}); });
vc.on("error", (...a) => errors.push({route: currentRoute, error: "console.error: " + a.map(String).join(" ").slice(0, 400)}));

const html = fs.readFileSync(file, "utf8");
const dom = new JSDOM(html, {
  runScripts: "dangerously", pretendToBeVisual: true, url: "https://atlas.test/index.html", virtualConsole: vc,
  beforeParse(w) {
    w.matchMedia = w.matchMedia || (() => ({matches: false, addEventListener() {}, removeEventListener() {}, addListener() {}}));
    w.scrollTo = () => {};
    w.Element.prototype.scrollIntoView = function () {};
    w.fetch = () => Promise.reject(new Error("no network in harness"));
    w.__rects = [];  // fillRect calls of the last UMAP draw: [w, h]
    const ctx = new Proxy({}, {get(t, k) {
      if (k === "fillRect") return (x, y, rw, rh) => w.__rects.push([rw, rh]);
      if (k === "measureText") return s => ({width: String(s).length * 6});
      if (k in t) return t[k];
      return () => {};
    }, set(t, k, v) { t[k] = v; return true; }});
    w.HTMLCanvasElement.prototype.getContext = function () { return ctx; };
  },
});
const w = dom.window;

function go(hash) {
  currentRoute = hash;
  const before = errors.length;
  try {
    w.location.hash = hash;
    w.dispatchEvent(new w.HashChangeEvent("hashchange"));
  } catch (e) { errors.push({route: hash, error: String(e.stack || e).split("\n").slice(0, 4).join(" | ")}); }
  const main = w.document.getElementById("main");
  const txt = (main && main.textContent || "").trim();
  if (txt.length < 20 && errors.length === before) errors.push({route: hash, error: "empty page"});
  return main;
}

const D = w.eval("typeof D === 'undefined' ? null : D");
if (!D) { console.log(JSON.stringify({ok: false, errors: [{route: "(load)", error: "D undefined: the script did not run"}, ...errors]}, null, 1)); process.exit(1); }
const pages = Object.keys(w.eval("pages"));
const enc = encodeURIComponent, take = a => a.slice(0, MAX);
const routes = [];
for (const p of pages) if (!["claim", "dataset", "cell", "gene", "statement", "paper", "programme", "region", "reference", "graph3d", "glossary_term"].includes(p)) routes.push("#" + p);
take(D.claims || []).forEach(c => routes.push("#claim/" + enc(c.id)));
(D.datasets || []).forEach(d => routes.push("#dataset/" + enc(d.dataset)));
(D.cell_order || []).filter(c => c !== "ALL").forEach(c => routes.push("#cell/" + enc(c)));
take(Object.keys(D.gene_claims || {})).forEach(g => routes.push("#gene/" + enc(g)));
take(D.statements || []).forEach(s => routes.push("#statement/" + enc(s.id || s.statement_id)));
take(Object.keys(D.manuscripts || {})).forEach(p => routes.push("#paper/" + enc(p)));
take(Object.keys(D.programmes || {})).forEach(p => routes.push("#programme/" + enc(p)));
take(Object.keys(D.sites || {})).forEach(s => routes.push("#region/" + enc(s)));
if (D.glossary) Object.keys(D.glossary).forEach(k => routes.push("#glossary/" + enc(k)));
for (const r of routes) go(r);

// controls: every range/select on the dataset pages must change what is drawn (the dot-size slider did not)
const controls = [];
for (const d of (D.datasets || []).slice(0, 3)) {
  const main = go("#dataset/" + enc(d.dataset));
  main.querySelectorAll("input[type=range]").forEach(inp => {
    const label = (inp.closest("label") || inp).textContent.trim() || inp.name || "range";
    w.__rects = []; w.eval("drawUmaps()"); const a = JSON.stringify(w.__rects.slice(0, 5)), na = w.__rects.length;
    inp.value = (+inp.value >= +inp.max ? inp.min : inp.max); inp.dispatchEvent(new w.Event("input", {bubbles: true}));
    const live = w.document.getElementById("main").contains(inp) ? "same" : "rerendered";
    w.__rects = []; w.eval("drawUmaps()"); const b = JSON.stringify(w.__rects.slice(0, 5));
    const fontChanged = /label/i.test(label);  // label size moves text, not the dots
    const changed = a !== b || fontChanged;
    controls.push({dataset: d.dataset, control: label, changed, points: na, live});
    if (!changed && na) errors.push({route: "#dataset/" + d.dataset, error: `control "${label}" changes nothing in the drawing`});
  });
}

// authors' markers (oktopy.markers): the dataset page's switch and the cell-type page's ordering toggle and select are
// delegated handlers; each must re-render its section with the change
const mk = {switch: 0, order: 0, select: 0};
if (D.markers) {
  const click = sel => { const b = w.document.querySelector(sel); if (b) b.dispatchEvent(new w.MouseEvent("click", {bubbles: true})); return !!b; };
  for (const d of Object.keys(D.celltypes || {}).filter(d => (D.markers.by_dataset[d] || []).length).slice(0, 3)) {
    go("#dataset/" + enc(d));
    const on = w.document.querySelectorAll("section.ctgenes text.mkhit").length;
    if (!click('[data-ctlit="off"]')) continue;
    const off = w.document.querySelectorAll("section.ctgenes text.mkhit").length + w.document.querySelectorAll("section.ctgenes .mkdeg").length;
    click('[data-ctlit="on"]');
    const back = w.document.querySelectorAll("section.ctgenes text.mkhit").length;
    if (off || back !== on) errors.push({route: "#dataset/" + d, error: `markers switch: ${on} highlighted, ${off} after off, ${back} after on`});
    else mk.switch++;
  }
  for (const c of Object.keys(D.markers.by_class)) {
    go("#cell/" + enc(c));
    if (!w.document.querySelector("section.mkcard select[data-mksel]")) continue;
    const rows = () => [...w.document.querySelectorAll("svg.mkhm > text[text-anchor=end]")].map(t => t.textContent).join("|");
    const before = rows();
    click('[data-mkorder="descriptor"]');
    if (!w.document.querySelector('section.mkcard [data-mkorder="descriptor"].on')) errors.push({route: "#cell/" + c, error: "ordering toggle did not switch"});
    else mk.order++;
    click('[data-mkorder="dataset"]');
    if (rows() !== before) errors.push({route: "#cell/" + c, error: "ordering by dataset again changed the rows"});
    const sel = w.document.querySelector("section.mkcard select[data-mksel]"), opts = [...sel.options].map(o => o.value);
    const last = opts[opts.length - 1];
    sel.value = last; sel.dispatchEvent(new w.Event("change", {bubbles: true}));
    const now = w.document.querySelector("section.mkcard select[data-mksel]");
    if (!now || now.value !== last) errors.push({route: "#cell/" + c, error: "the subclass select did not re-render the matches"});
    else mk.select++;
  }
}

const out = {ok: errors.length === 0, routes: routes.length, errors, controls, markers: mk};
if (opt("--json")) fs.writeFileSync(opt("--json"), JSON.stringify(out, null, 1));
console.log(JSON.stringify({ok: out.ok, routes: out.routes, n_errors: errors.length, errors: errors.slice(0, 60), controls, markers: mk}, null, 1));
process.exit(out.ok ? 0 : 1);
