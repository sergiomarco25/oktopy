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
  ok(main().includes("How the cells were annotated"), "dataset " + d + " shows how its cells were annotated");
  // the genes section needs genes: a dataset with one class has no one-vs-rest DEGs. The heatmap is the default
  // view, the dot plot is behind the toggle.
  if (run(`(D.celltypes[${JSON.stringify(d)}].genes || []).length`))
    ok(main().includes("Genes that mark each class") && /class="cthm"/.test(main()),
       "dataset " + d + " shows the genes that mark each class"); }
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
// experiments (oktopy.experiments): the Claims page filter, the dataset page's own filter bar, claim cards, gene
// sections and the former claim ids
let expOk = false;
if (run(`EXPS.length`)) {
  const rows = () => (mat().match(/class="mrow"/g) || []).length;
  const want = run(`new Set(EXPS.flatMap(x => x.claims).filter(c => C[c])).size`), all = run(`D.claims.length`);
  run(`Object.assign(cf, CF0); cf.exp = "with"; location.hash = "#claims"; route();`);
  ok(rows() === want && +mat().match(/>(\d+) claims</)[1] === want, "the filter 'With experimental validation' lists the validated claims");
  ok(mat().includes('class="xmark"'), "validated claims carry the marker");
  for (const a of run(`EXP_ASSAYS`)) {
    run(`cf.assay = ${JSON.stringify(a)}; drawMatrix();`);
    ok(rows() === run(`D.claims.filter(c => (EXP_C[c.id] || []).some(x => x.assay === ${JSON.stringify(a)})).length`), "assay filter " + a);
  }
  run(`cf.exp = "without"; cf.assay = ""; drawMatrix();`);
  ok(rows() === all - want, "the filter 'Without experimental validation' lists the others");
  run(`Object.assign(cf, CF0);`);
  const dsx = run(`(EXPS.flatMap(x => x.claims).map(c => C[c]?.ds).find(d => d && DS[d])) || ""`);
  if (dsx) {
    run(`location.hash = "#dataset/" + ${JSON.stringify(encodeURIComponent(dsx))}; route();`);
    ok(main().includes('id="dcfe"') && !main().includes('id="dcfd"'), "a dataset page shows the filter bar without the source-dataset select");
    run(`dcf.exp = "with"; drawDsClaims();`);
    const n = (el("#dcl").innerHTML.match(/<tr data-href="#claim\//g) || []).length;
    ok(n === run(`dsClaims(${JSON.stringify(dsx)}).filter(c => EXP_C[c.id]).length`), "the dataset page filters its claims");
    ok(run(`cf.exp`) === "", "the dataset page's filter leaves the Claims page's alone");
    run(`dcf.exp = "";`);
  }
  for (const x of run(`EXPS.map(x => [x.id, x.claims[0], x.targets, x.former_claim_id || ""])`)) {
    const [xid, cid, targets, former] = x;
    run(`location.hash = "#claim/" + ${JSON.stringify(encodeURIComponent(cid))}; route();`);
    ok(main().includes("Experimental validation") && main().includes(`id="exp-${xid}"`), `claim ${cid} shows experiment ${xid}`);
    const g = String(targets).split(";")[0];
    run(`location.hash = "#gene/" + ${JSON.stringify(encodeURIComponent(g))}; route();`);
    ok(main().includes("Experimental validations") && main().includes(xid), `gene ${g} lists experiment ${xid}`);
    if (former) {
      run(`location.hash = "#claim/" + ${JSON.stringify(encodeURIComponent(former))}; route();`);
      ok(!main().includes("Unknown claim") && main().includes(`xcard on" id="exp-${xid}"`) && main().includes(`${former} is no longer a claim`), `#claim/${former} opens ${cid} at ${xid}`);
    }
  }
  expOk = true;
}
// donor metadata (oktopy.donors): the Datasets page's donor table and each dataset page's panel per diagnosis group
let donOk = false;
const donDs = run(`Object.keys(D.donors || {})`);
if (donDs.length) {
  run(`location.hash = "#datasets"; route();`);
  ok(!run(`DCFG.table.length`) || main().includes("<h2>Donor metadata</h2>"), "the Datasets page shows the donor table");
  for (const d of donDs.slice(0, 5)) {
    run(`location.hash = "#dataset/" + ${JSON.stringify(d)}; route();`);
    ok(main().includes("Donors: what this dataset reports"), "dataset " + d + " shows its donor metadata");
  }
  donOk = true;
}
console.log("ok " + checks + (expOk ? " experiments ok" : "") + (donOk ? " donors ok" : ""));
