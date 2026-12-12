// Runs an atlas page's script in node against stub DOM objects and renders its main views: the claims table in
// every dataset order, each claim page in every "group by", the datasets and genes pages. Any exception fails.
// usage: node atlas_smoke.js atlas.html            (prints "ok <checks>" on success)
"use strict";
const fs = require("fs"), vm = require("vm");
const html = fs.readFileSync(process.argv[2], "utf8");
const js = html.slice(html.indexOf("<script>") + 8, html.lastIndexOf("</script>"));

const els = {};
const fake = name => {  // an element: remembers innerHTML and value, every other property or method is a no-op
  const store = {innerHTML: "", value: "", style: {}, dataset: {}, checked: false, offsetWidth: 0, offsetHeight: 0,
    classList: {toggle() {}, add() {}, remove() {}, contains: () => false}};
  return new Proxy(store, {get: (t, k) => k in t ? t[k] : k === Symbol.toPrimitive ? undefined : typeof k === "string" && /^(query|get)/.test(k) ? (s => k.endsWith("All") ? [] : el(String(s))) : () => fake(name + "." + String(k)),
    set: (t, k, v) => { t[k] = v; return true; }});
};
const el = s => (els[s] ??= fake(s));
const location = {hash: ""};
const ctx = {console, location, setTimeout: () => 0, clearTimeout() {}, requestAnimationFrame: () => 0,
  innerWidth: 1400, innerHeight: 900, scrollY: 0, scrollTo() {}, addEventListener() {},
  getComputedStyle: () => ({getPropertyValue: () => ""}), matchMedia: () => ({matches: false, addEventListener() {}}),
  localStorage: {getItem: () => null, setItem() {}}, fetch: () => Promise.reject(new Error("no network")),
  URLSearchParams, Intl, performance: {now: () => 0}};
ctx.document = {querySelector: el, querySelectorAll: () => [], getElementById: id => el("#" + id), addEventListener() {},
  createElement: t => fake(t), body: el("body"), documentElement: el("html")};
ctx.window = ctx;
vm.createContext(ctx);
vm.runInContext(js, ctx, {filename: "atlas.js"});

const run = code => vm.runInContext(code, ctx);
const main = () => el("#main").innerHTML, mat = () => el("#cmat").innerHTML;
let checks = 0;
const ok = (cond, what) => { if (!cond) throw new Error("failed: " + what); checks++; };

run(`location.hash = "#claims"; route();`);
ok(/claims<\/div>/.test(mat()), "the claims table renders");
const n = mat().match(/>(\d+) claims</);
ok(n && +n[1] > 0, "the claims table lists claims");
const orders = run(`[...Object.keys(DS_ORDER), "donors"]`);
for (const o of orders) {
  run(`cf.order = ${JSON.stringify(o)}; drawMatrix();`);
  ok(mat().match(/>(\d+) claims</)[1] === n[1], `order "${o}" keeps every claim`);
  ok((mat().match(/class="mrow"/g) || []).length === +n[1], `order "${o}" draws every row`);
}
run(`cf.order = ""; for (const [k] of GP_OPTS) { cf.gp = k; drawMatrix(); } cf.gp = ""; drawMatrix();`);
checks++;
const ids = run(`D.claims.slice(0, 40).map(c => c.id)`);
const bys = ["", ...run(`Object.keys(GRP_OPTS())`)];
for (const id of ids) for (const by of bys) {
  run(`testState.by = ${JSON.stringify(by)}; location.hash = "#claim/" + ${JSON.stringify(encodeURIComponent(id))}; route();`);
  ok(main().includes("All tests") && !main().includes("Unknown claim"), `claim ${id} by "${by}" renders`);
}
run(`location.hash = "#home"; route();`); ok(main().includes("Figure 1"), "the landing page renders its figures");
run(`location.hash = "#methods"; route();`); ok(/How this \w[\w ]* was made/.test(main()), "the methods page renders");
for (const d of run(`D.datasets.slice(0, 3).map(d => d.dataset)`)) { run(`location.hash = "#dataset/" + ${JSON.stringify(d)}; route();`); ok(main().length > 0, "dataset " + d + " renders"); }
// cell-type annotation (results/celltypes) and the other species' tests on the dataset pages
for (const d of run(`Object.keys(D.celltypes || {})`)) { run(`location.hash = "#dataset/" + ${JSON.stringify(d)}; route();`);
  ok(main().includes("How the cells were annotated") && main().includes('class="dotplot"'), "dataset " + d + " shows its annotation and dot plot"); }
for (const d of run(`[...new Set((GRPD.species_tests || []).map(e => e.d))]`)) { run(`location.hash = "#dataset/" + ${JSON.stringify(d)}; route();`);
  ok(main().includes("as context"), "dataset " + d + " shows the other species' tests"); }
// annotated papers inside the page
if (run(`HAS_MS`)) {
  run(`location.hash = "#papers"; route();`); ok(main().includes("The papers behind the claims"), "the papers index renders");
  for (const p of run(`Object.keys(MS)`)) {
    const c = run(`Object.keys(MS[${JSON.stringify(p)}].claims)[0] || ""`);
    run(`location.hash = "#paper/" + ${JSON.stringify(encodeURIComponent(p))} + "/" + ${JSON.stringify(encodeURIComponent(c))}; route();`);
    ok(main().includes('href="#papers"') && main().includes("mcard"), "paper " + p + " renders with its claim notes");
    if (run(`MS[${JSON.stringify(p)}].mode`) === "full" && Object.keys(run(`MS[${JSON.stringify(p)}].main || {}`)).length)
      ok(main().includes('class="mslot"') && !main().includes("<aside"), "paper " + p + " keeps its notes folded under the paragraphs");
  }
  const linked = run(`D.claims.find(c => MS[c.paper] && c.quote)?.id || ""`);
  if (linked) { run(`location.hash = "#claim/" + ${JSON.stringify(encodeURIComponent(linked))}; route();`);
    ok(main().includes("read it in the paper"), "a claim page links to its sentence in the paper"); }
}
for (const h of ["#summary", "#datasets", "#overview", "#genes", "#cells", "#consensus"]) { run(`location.hash = ${JSON.stringify(h)}; route();`); ok(main().length > 0, h + " renders"); }
// genes pooled per comparison (oktopy atlas gene_meta)
if (run(`GCONS.length`)) {
  for (const con of run(`GCONS.map(c => c.code)`)) { run(`geneState.con = ${JSON.stringify(con)}; location.hash = "#genes"; route();`);
    ok(main().includes("Which genes change") && main().includes("Figure 1"), "the genes page renders for " + con); }
  const gn = run(`D.genes[0].gene`); run(`location.hash = "#gene/" + ${JSON.stringify(encodeURIComponent(gn))}; route();`);
  ok(main().includes("Across cell types, in each comparison"), "a gene page renders its comparison panel");
  run(`location.hash = "#cell/" + encodeURIComponent(D.genes[0].cell_class); route();`); ok(main().length > 0, "a cell page renders with pooled genes");
}
console.log("ok " + checks);
