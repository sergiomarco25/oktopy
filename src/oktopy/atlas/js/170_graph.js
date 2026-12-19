// ------------------------------------------------------------------ knowledge graph (oktopy.kg via D.kg)
const KG = (() => {
  const nodes = D.kg.nodes.map(([id, type, label, a], i) => ({i, id, type, label, ...a}));
  const byId = Object.fromEntries(nodes.map(n => [n.id, n]));
  const adj = nodes.map(() => []);
  D.kg.edges.forEach(([s, t, rel, a], k) => { adj[s].push(k); adj[t].push(k); });
  return {nodes, byId, adj, edges: D.kg.edges, rel: D.kg.relations};
})();
const KG_TYPE = {claim: "claim", paper: "paper", dataset: "dataset", cell: "cell type", region: "region", gene: "gene", theme: "theme", statement: "consensus statement", background: "reference knowledge", question: "question", experiment: "experiment"};
const KG_GROUP = {statement: "know", background: "know", question: "know", experiment: "src", cell: "bio", region: "bio", gene: "bio", theme: "bio", paper: "src", dataset: "src"};
const KG_GROUP_NAME = {know: "Consensus, reference knowledge, questions", bio: "Cell types, regions, genes, themes", src: "Papers and datasets"};
const KG_LAB = 30, kgLab = n => n.type === "statement" ? (n.short || n.label) : n.label;
const GV = {hops: 1, genes: true, themes: false, tests: null, q: ""};
const kgPage = n => {
  const k = n.id.slice(n.type.length + 1);
  if (n.type === "claim" && C[k]) return "#claim/" + enc(k);
  if (n.type === "experiment" && EXP_ID[k]) return `#claim/${enc(EXP_ID[k].claims[0])}/${enc(k)}`;
  if (n.type === "dataset" && DS[k]) return "#dataset/" + enc(k);
  if (n.type === "statement") return "#statement/" + enc(k);
  if (n.type === "background") return "#reference/" + enc(k);
  if (n.type === "gene") return "#gene/" + enc(k);
  if (n.type === "cell") { const c = k === "All" ? "ALL" : k; return CELLS.includes(c) ? "#cell/" + enc(c) : null; }
  if (n.type === "region") { const s = Object.keys(D.sites).find(s => (D.sites[s].regions || []).includes(k)); return s ? "#region/" + enc(s) : null; }
  return null;
};
const kgEdgeCol = (rel, a) => /^(supports|supports_statement|establishes|consistent_with)$/.test(rel) ? "var(--good)" : /^(opposes_statement|contrasts_with)$/.test(rel) ? "var(--crit)"
  : rel === "tested_in" ? ({reproduced: "var(--good)", contradicted: "var(--crit)", direction_only: "var(--good-soft)"}[a.outcome] || "var(--none)") : "var(--line)";
const kgTip = n => tip(n.type === "claim" ? n.id.slice(6) : n.label, [KG_TYPE[n.type],
  n.type === "claim" ? esc(n.label) : null, n.verdict ? `${esc(n.verdict)}${n.certainty ? ", " + esc(n.certainty).toLowerCase() + " certainty" : ""}` : null,
  n.n_claims ? `${n.n_claims} claims` : null, n.n_donors ? `${n.n_donors} donors` : null, n.ontology_id ? esc(n.ontology_id) : null]);

// neighbourhood of a focus node, capped; overview = consensus statements, reference knowledge and cell types linked through claims
function kgBall(f) {
  const tests = GV.tests ?? ["claim", "dataset"].includes(f.type);
  const okEdge = rel => (tests || rel !== "tested_in") && (GV.themes || f.type === "theme" || rel !== "has_theme") && (GV.genes || f.type === "gene" || rel !== "names_gene");
  const dist = new Map([[f.i, 0]]); let frontier = [f.i]; const cap = 140;
  for (let h = 1; h <= GV.hops && dist.size < cap; h++) {
    const nxt = new Set();
    frontier.forEach(u => KG.adj[u].forEach(k => { const [s, t, rel] = KG.edges[k]; const v = s === u ? t : s; if (!dist.has(v) && okEdge(rel)) nxt.add(v); }));
    const order = [...nxt].sort((a, b) => (KG.nodes[a].type === "claim") - (KG.nodes[b].type === "claim") || KG.adj[b].length - KG.adj[a].length);
    frontier = order.slice(0, cap - dist.size); frontier.forEach(v => dist.set(v, h));
  }
  const links = []; dist.forEach((_, u) => KG.adj[u].forEach(k => { const [s, t, rel, a] = KG.edges[k]; if (s === u && dist.has(t) && okEdge(rel)) links.push({s, t, rel, a}); }));
  return {ids: [...dist.keys()], dist, links, capped: dist.size >= cap};
}
function kgOverview() {
  const keep = KG.nodes.filter(n => ["statement", "background"].includes(n.type) || (n.type === "cell" && n.id !== "cell:All"));
  const ix = new Set(keep.map(n => n.i)), w = new Map();
  keep.filter(n => n.type === "statement").forEach(st => KG.adj[st.i].forEach(k => {
    const [c, , rel] = KG.edges[k]; if (!/_statement$/.test(rel)) return;
    KG.adj[c].forEach(k2 => { const [s, t, r2] = KG.edges[k2]; if (r2 === "about_cell_type" && s === c && ix.has(t)) { const key = st.i + "|" + t + "|" + rel; w.set(key, (w.get(key) || 0) + 1); } });
  }));
  const links = [...w].filter(([, n]) => n >= 2).map(([key, n]) => { const [s, t, rel] = key.split("|"); return {s: +s, t: +t, rel, a: {}, w: n}; });
  keep.filter(n => n.type === "background").forEach(b => KG.adj[b.i].forEach(k => { const [s, t, rel, a] = KG.edges[k]; if (s === b.i && ix.has(t)) links.push({s, t, rel, a}); }));
  const used = new Set(links.flatMap(l => [l.s, l.t]));
  return {ids: keep.filter(n => used.has(n.i)).map(n => n.i), dist: new Map(), links, capped: false};
}
function kgLayout(ids, links, W, H, focus) {
  const P = new Map(), golden = Math.PI * (3 - Math.sqrt(5));
  const size = i => { const n = KG.nodes[i]; return n.type === "claim" ? [12, 12] : [Math.min(KG_LAB, kgLab(n).length) * 6.4 + 18, 22]; };
  ids.forEach((i, k) => { const r = i === focus ? 0 : 40 + 9 * Math.sqrt(k + 1) * 6; P.set(i, {x: W / 2 + r * Math.cos(k * golden), y: H / 2 + r * Math.sin(k * golden), s: size(i)}); });
  const L = links.map(l => ({a: P.get(l.s), b: P.get(l.t), len: (KG.nodes[l.s].type === "claim" && KG.nodes[l.t].type === "claim") ? 40 : 90}));
  const arr = [...P.values()];
  for (let it = 0; it < 300; it++) {
    const al = 1 - it / 300;
    for (let p = 0; p < arr.length; p++) for (let q = p + 1; q < arr.length; q++) {
      const A = arr[p], B = arr[q]; let dx = B.x - A.x, dy = B.y - A.y; const d2 = Math.max(dx * dx + dy * dy, 30), d = Math.sqrt(d2);
      const room = (A.s[0] + B.s[0]) / 2 + 8; const f = (900 / d2 + (d < room ? (room - d) * 0.25 : 0)) * al; dx /= d; dy /= d;
      A.x -= dx * f; A.y -= dy * f; B.x += dx * f; B.y += dy * f;
    }
    L.forEach(({a, b, len}) => { const dx = b.x - a.x, dy = b.y - a.y, d = Math.max(Math.hypot(dx, dy), 1), f = (d - len) * 0.04 * al; a.x += dx / d * f; a.y += dy / d * f; b.x -= dx / d * f; b.y -= dy / d * f; });
    arr.forEach(p => { p.x += (W / 2 - p.x) * 0.012 * al; p.y += (H / 2 - p.y) * 0.02 * al; });
    if (focus != null) Object.assign(P.get(focus), {x: W / 2, y: H / 2});
  }
  for (let it = 0; it < 80; it++) { let moved = false;  // remove remaining box overlaps (labels must not collide)
    for (let p = 0; p < arr.length; p++) for (let q = p + 1; q < arr.length; q++) {
      const A = arr[p], B = arr[q], dx = B.x - A.x, dy = B.y - A.y;
      const ox = (A.s[0] + B.s[0]) / 2 + 6 - Math.abs(dx), oy = (A.s[1] + B.s[1]) / 2 + 5 - Math.abs(dy);
      if (ox > 0 && oy > 0) { moved = true; const fixA = A === P.get(focus), fixB = B === P.get(focus);
        const m = (ox < oy * 2 ? ox : oy) / (fixA || fixB ? 1 : 2), sx = ox < oy * 2 ? (dx < 0 ? -1 : 1) : 0, sy = ox < oy * 2 ? 0 : (dy < 0 ? -1 : 1);
        if (!fixA) { A.x -= sx * m; A.y -= sy * m; } if (!fixB) { B.x += sx * m; B.y += sy * m; } } }
    if (!moved) break; }
  return P;
}
function kgSvg(ball, focus) {
  const W = 960, H = ball.ids.length > 60 ? 680 : 560, P = kgLayout(ball.ids, ball.links, W, H, focus);
  const pts = [...P.values()], pad = 16;  // fit the view to the drawing
  let x0 = Math.min(...pts.map(p => p.x - p.s[0] / 2)) - pad, x1 = Math.max(...pts.map(p => p.x + p.s[0] / 2)) + pad;
  let y0 = Math.min(...pts.map(p => p.y - p.s[1] / 2)) - pad, y1 = Math.max(...pts.map(p => p.y + p.s[1] / 2)) + pad;
  if (x1 - x0 < 520) { const c = (x0 + x1) / 2; x0 = c - 260; x1 = c + 260; } if (y1 - y0 < 300) { const c = (y0 + y1) / 2; y0 = c - 150; y1 = c + 150; }
  const maxw = Math.max(1, ...ball.links.map(l => l.w || 1));
  const lines = ball.links.map(l => { const a = P.get(l.s), b = P.get(l.t);
    return `<line x1="${a.x.toFixed(1)}" y1="${a.y.toFixed(1)}" x2="${b.x.toFixed(1)}" y2="${b.y.toFixed(1)}" stroke="${kgEdgeCol(l.rel, l.a)}" stroke-width="${l.w ? 1 + 4 * l.w / maxw : 1.4}" ${l.rel === "tested_in" ? 'stroke-dasharray="3 3"' : ""} opacity=".8"><title>${esc(KG.nodes[l.s].id)} ${esc(l.rel)} ${esc(KG.nodes[l.t].id)}${l.w ? ` (${l.w} claims)` : ""}</title></line>`; }).join("");
  const nodes = ball.ids.map(i => { const n = KG.nodes[i], p = P.get(i), on = i === focus;
    const attrs = `data-href="#graph/${enc(n.id)}" data-tip="${esc(kgTip(n))}"`;
    if (n.type === "claim") return `<g ${attrs}><circle cx="${p.x.toFixed(1)}" cy="${p.y.toFixed(1)}" r="${on ? 10 : 6}" fill="${VCOL(n.verdict)}" stroke="var(--panel)" stroke-width="2"/>${on ? `<circle cx="${p.x.toFixed(1)}" cy="${p.y.toFixed(1)}" r="14" fill="none" stroke="var(--ink)" stroke-width="1.5"/>` : ""}</g>`;
    const lab = kgLab(n), t = lab.length > KG_LAB ? lab.slice(0, KG_LAB - 1) + "…" : lab, w = p.s[0];
    return `<g ${attrs}><rect x="${(p.x - w / 2).toFixed(1)}" y="${(p.y - 11).toFixed(1)}" width="${w.toFixed(1)}" height="22" rx="11" fill="var(--panel)" stroke="var(--g-${KG_GROUP[n.type]})" stroke-width="${on ? 3 : 1.6}"/><text x="${p.x.toFixed(1)}" y="${(p.y + 4).toFixed(1)}" text-anchor="middle" class="lab" style="font-size:11.5px${on ? ";font-weight:700" : ""}">${esc(t)}</text></g>`; }).join("");
  return `<svg viewBox="${x0.toFixed(0)} ${y0.toFixed(0)} ${(x1 - x0).toFixed(0)} ${(y1 - y0).toFixed(0)}" width="100%" style="max-height:78vh;background:var(--bg);border-radius:10px;border:1px solid var(--line)" role="img" aria-label="Knowledge graph">${lines}${nodes}</svg>`;
}
const kgLegend = () => `<div class="legend">${Object.entries(KG_GROUP_NAME).map(([g, t]) => `<span><i style="background:var(--panel);border:2px solid var(--g-${g});border-radius:7px"></i>${t}</span>`).join("")}
  <span>Claims, by verdict:</span>${["Supported", "Partly supported", "Inconclusive", "Contradicted", "Untested"].map(v => `<span><i style="background:${VCOL(v)};border-radius:50%"></i>${v}</span>`).join("")}</div>
  <div class="legend"><span><i style="background:var(--good);height:3px"></i>supports</span><span><i style="background:var(--crit);height:3px"></i>opposes or contrasts</span><span><i style="background:repeating-linear-gradient(90deg,var(--good) 0 3px,transparent 3px 6px);height:3px"></i>re-test in a dataset (green reproduced, red contradicted, grey not reproduced)</span><span><i style="background:var(--line);height:3px"></i>other link</span></div>`;
function kgFind() {
  const q = GV.q.trim().toLowerCase(); if (q.length < 2) return "";
  const hits = KG.nodes.filter(n => n.id.toLowerCase().includes(q) || n.label.toLowerCase().includes(q)).sort((a, b) => (a.type === "claim") - (b.type === "claim") || KG.adj[b.i].length - KG.adj[a.i].length).slice(0, 14);
  return hits.map(n => `<a class="chip" href="#graph/${enc(n.id)}">${esc(n.type === "claim" ? n.id.slice(6) + ": " + n.label.slice(0, 60) : n.label)} <small style="color:var(--muted)">${KG_TYPE[n.type]}</small></a>`).join("") || `<span class="sub">No matches</span>`;
}
const kgControls = f => `<div class="controls" style="margin:8px 0">
  <input class="f" id="kgq" placeholder="Find a claim, gene, cell type, dataset…" value="${esc(GV.q)}" style="width:280px" autocomplete="off">
  ${f ? `<label class="sub"><select id="kghops"><option value="1"${GV.hops === 1 ? " selected" : ""}>1 step</option><option value="2"${GV.hops === 2 ? " selected" : ""}>2 steps</option></select> around it</label>
  <label class="sub"><input type="checkbox" data-kg="tests"${(GV.tests ?? ["claim", "dataset"].includes(f.type)) ? " checked" : ""}> re-tests</label>
  <label class="sub"><input type="checkbox" data-kg="genes"${GV.genes ? " checked" : ""}> genes</label>
  <label class="sub"><input type="checkbox" data-kg="themes"${GV.themes ? " checked" : ""}> themes</label>` : ""}</div><div id="kgfind" style="margin-bottom:6px">${kgFind()}</div>`;
function kgSide(f) {
  const groups = {};
  KG.adj[f.i].forEach(k => { const [s, t, rel, a] = KG.edges[k]; const v = KG.nodes[s === f.i ? t : s]; const key = s === f.i ? rel : `${rel} (from)`; (groups[key] ||= []).push([v, a]); });
  const page = kgPage(f);
  return `<div class="crumb">${KG_TYPE[f.type]}${f.ontology_id ? ` <span class="oid">${esc(f.ontology_id)}</span>` : ""}</div>
    <h2 style="font-size:18px">${esc(f.type === "claim" ? f.label : f.label)}</h2>
    ${f.verdict ? `<p>${f.type === "claim" ? ratingBadge(f) : `<span class="badge">${esc(f.verdict)}</span>`}</p>` : ""}
    ${page ? `<p><a href="${page}">Open the ${KG_TYPE[f.type]} page →</a></p>` : ""}
    <p class="sub">${KG.adj[f.i].length} links. Click a node to move there; hover for details.</p>
    ${Object.entries(groups).sort((a, b) => b[1].length - a[1].length).map(([rel, vs]) => `<details${vs.length <= 8 ? " open" : ""}><summary><b>${esc(rel.replace(/_/g, " "))}</b> <span class="sub">${vs.length}</span></summary>
      <div style="margin:4px 0 8px">${vs.slice(0, 60).map(([v, a]) => `<a class="chip" href="#graph/${enc(v.id)}" data-tip="${esc(kgTip(v))}">${v.type === "claim" ? `<i style="display:inline-block;width:8px;height:8px;border-radius:50%;background:${VCOL(v.verdict)}"></i> ${esc(v.id.slice(6))}` : esc(v.type === "statement" ? v.short || v.label : v.label)}${a.outcome ? ` · ${esc(a.outcome.replace("_", " "))}` : ""}</a>`).join("")}${vs.length > 60 ? `<span class="sub"> +${vs.length - 60} more</span>` : ""}</div></details>`).join("")}`;
}
pages.graph = id => {
  const f = id ? KG.byId[id] : null;
  if (id && !f) return `<div class="empty">Unknown node ${esc(id)}. <a href="#graph">Back to the map</a></div>`;
  const ball = f ? kgBall(f) : kgOverview();
  const nt = Object.entries(D.kg.nodes.reduce((m, n) => (m[n[1]] = (m[n[1]] || 0) + 1, m), {}));
  return `${f ? `<div class="crumb"><a href="#graph">Knowledge graph</a> › ${esc(f.id)}</div>` : ""}
  <h1>${f ? "Around this record" : "Knowledge graph"}</h1>
  <p class="lead">${f ? `Everything linked to it in the claim store${GV.hops === 2 ? ", two steps out" : ""}: ${ball.ids.length - 1} records${ball.capped ? " (capped at 140; claims are dropped first)" : ""}.`
    : `The ${esc(NOUN)} as one network of ${KG.nodes.length.toLocaleString()} records and ${KG.edges.length.toLocaleString()} links: ${nt.map(([t, n]) => `${n} ${KG_TYPE[t]}${n > 1 && !/s$/.test(KG_TYPE[t]) ? "s" : ""}`).join(", ")}. The map below shows the consensus statements, the reference knowledge behind them and the cell types their claims are about (line width = number of claims). Find any record to see its neighbourhood.`}</p>
  <p><a class="pill" style="font-size:14px;padding:6px 14px" href="#graph3d${f ? "/" + enc(f.id) : ""}">Explore everything in 3D, full screen →</a></p>
  ${kgControls(f)}
  <div class="kgwrap"><div>${kgSvg(ball, f ? f.i : null)}${kgLegend()}</div>
  <div>${f ? kgSide(f) : `<h3>Start from</h3>${(F.graph_start || ["statement:CS01", "cell:Microglia", "cell:Astrocytes", "cell:Excitatory neurons", "gene:" + (Object.entries(D.gene_claims).sort((a, b) => b[1][0].length - a[1][0].length)[0] || [""])[0], "dataset:" + (D.datasets[0] || {}).dataset, "claim:" + (D.claims[0] || {}).id]).filter(x => KG.byId[x]).map(x => `<a class="chip" href="#graph/${enc(x)}">${esc(KG.byId[x].type === "statement" ? KG.byId[x].short : KG.byId[x].type === "claim" ? x.slice(6) : KG.byId[x].label)}</a>`).join("")}
    <p class="note">The same graph is exported for Cytoscape or Gephi (results/store/knowledge_graph.graphml) and can be queried from Claude through the claim-store MCP server (neighbours, connect).</p>`}</div></div>`;
};
document.addEventListener("input", e => { if (e.target.id === "kgq") { GV.q = e.target.value; $("#kgfind").innerHTML = kgFind(); } });
document.addEventListener("change", e => {
  if (e.target.id === "kghops") { GV.hops = +e.target.value; rerender(); }
  const k = e.target.dataset?.kg; if (k) { GV[k] = e.target.checked; rerender(); }
});

// ------------------------------------------------------------------ 3D knowledge graph (full screen, #graph3d[/node id])
// Claims, consensus statements and reference knowledge in one rotatable, zoomable 3D view (3d-force-graph /
// three.js, loaded on first use). Papers, datasets, genes, cell types, regions and themes are not drawn: they become colourings, and stay
// in the layout as invisible anchors so claims that share them sit together.
const G3_LIB = "https://cdn.jsdelivr.net/npm/3d-force-graph@1.73.4/dist/3d-force-graph.min.js";
const G3_TYPES = ["claim", "statement", "background"];
const G3_HIDDEN = new Set(["paper", "dataset", "gene", "cell", "region", "theme", "question"]);  // layout anchors only
const G3_PAL = {light: ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"], dark: ["#3987e5", "#d95926", "#199e70", "#c98500", "#d55181", "#008300", "#9085e9", "#e66767"]};
const G3_RAMP = {light: ["#184f95", "#2a78d6", "#6da7ec", "#b7d3f6"], dark: ["#9ec5f4", "#5598e7", "#256abf", "#104281"]};  // certainty: High -> Very low
const G3_EDGE = {consensus: "Consensus statements and reference knowledge", agree: "Claims that agree with each other", similar: "Similar in meaning (embedding neighbours)"};
const g3EdgeGroup = rel => rel === "similar" ? "similar" : rel === "agrees_with" ? "agree"
  : /^(supports_statement|opposes_statement|bears_on|establishes|consistent_with|supports|contrasts_with)$/.test(rel) ? "consensus" : "anchor";
let G3V = {}; const g3v = n => G3V[n] ??= css(n);
const G3 = {lib: null, fg: null, mode: "network", scheme: "type", labels: false, topicLabels: true, rotate: true, lastInput: Date.now(),
  hideT: new Set(), hideE: new Set(["similar"]), hideC: new Set(), focus: null, near: null, q: "", pick: false, path: null};
const g3Dark = () => document.documentElement.dataset.theme === "dark";
const g3Slot = i => G3_PAL[g3Dark() ? "dark" : "light"][i];
const g3Mix = (hex, bg, t) => { const p = h => [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16)); if (!/^#[0-9a-f]{6}$/i.test(hex) || !/^#[0-9a-f]{6}$/i.test(bg)) return hex;
  const a = p(hex), b = p(bg); return "#" + a.map((x, i) => Math.round(x * (1 - t) + b[i] * t).toString(16).padStart(2, "0")).join(""); };
const g3Claim = n => n.type === "claim" ? C[n.id.slice(6)] : null;
const g3First = s => split(s)[0];
const g3Of = (n, fn) => { const c = g3Claim(n); return c ? fn(c) : null; };
const G3_KIND = {composition: "Cell composition", state_enrichment: "Cell composition", de_gene: "Gene expression", de_pathway: "Pathways and programmes", genetic_enrichment: "Genetic risk",
  state_existence: "Cell states", pathology_association: "Pathology association", communication: "Cell communication", trajectory: "Trajectory"};
const G3_CONTRAST = {case_control: "Disease vs control", within: "Within disease", stage: "Stage or severity", continuous: "Stage or severity", ageing: "Ageing", genotype: "Genotype",
  donor_group: "Other donor groups", covariate: "Other donor groups"};
const G3_RT = (() => {  // re-test outcome per claim, from its tested_in links (role replication)
  const t = {}; KG.edges.forEach(([s, , rel, a]) => { if (rel !== "tested_in" || (a?.role && a.role !== "replication")) return; const o = (t[s] ||= {r: 0, f: 0, d: 0});
    a?.outcome === "reproduced" ? o.r++ : /not_reproduced|contradicted/.test(a?.outcome || "") ? o.f++ : o.d++; });
  const m = {}; KG.nodes.forEach(n => { if (n.type !== "claim") return; const o = t[n.i]; m[n.i] = !o ? "none" : !(o.r + o.f) ? "dir" : o.r / (o.r + o.f) >= 2 / 3 ? "rep" : o.r / (o.r + o.f) < 1 / 3 ? "fail" : "mix"; });
  return m; })();

// ---- colour schemes: every category of the store. Up to 8 coloured categories in fixed order (dataviz palette); the rest fold into "other".
const G3_LINEAGE = Object.assign({"Excitatory neurons": "Neurons", "Inhibitory neurons": "Neurons", "Neurons (other)": "Neurons",
  Astrocytes: "Astrocytes", Microglia: "Microglia and immune", "Immune (other)": "Microglia and immune", Oligodendrocytes: "Oligodendrocyte lineage",
  OPCs: "Oligodendrocyte lineage", Endothelial: "Vascular", Pericytes: "Vascular", Fibroblasts: "Vascular", "T cells": "T cells"}, F.lineages || {});
const G3_TOPIC = (() => { const m = {}; (D.kg.topics?.members || []).forEach(([i, k]) => m[i] = k); return m; })();
const g3Lineage = cts => { const ls = [...new Set(split(cts).map(x => G3_LINEAGE[x] || "several"))]; return ls.length === 1 ? ls[0] : "several"; };
const g3RegionGroup = n => { if (n.type === "region") return n.region_group || null; const c = g3Claim(n); if (!c) return null; const gs = [...new Set(split(c.region_groups))]; return gs.length === 1 ? gs[0] : "several"; };
function g3Ranked(fn, keep = 8) {  // categories by claim count, largest first; past `keep` they fold into "other"
  const cnt = {}; KG.nodes.forEach(n => { if (n.type === "claim") { const k = fn(n); if (k != null && k !== "several") cnt[k] = (cnt[k] || 0) + 1; } });
  return Object.keys(cnt).sort((a, b) => cnt[b] - cnt[a]).slice(0, keep);
}
const G3_SCHEMES = {
  type: {name: "Record type", of: n => n.type, cats: () => G3_TYPES.map(t => [t, KG_TYPE[t]])},
  verdict: {name: "Claim verdict", of: n => n.type !== "claim" ? null : /^Supported/.test(n.verdict) ? "s" : /Partly|Likely supported/.test(n.verdict) ? "p" : /Contradicted/.test(n.verdict) ? "c" : /Untested/.test(n.verdict) || !n.verdict ? "u" : "i",
    cats: () => [["s", "Supported"], ["p", "Likely or partly supported"], ["i", "Inconclusive / no effect"], ["c", "Contradicted"], ["u", "Untested"]],
    col: k => ({s: g3v("--good"), p: g3v("--warn"), i: g3v("--none"), c: g3v("--crit"), u: g3v("--untested")})[k]},
  certainty: {name: "Certainty of the rating", of: n => n.type !== "claim" ? null : /Untested/.test(n.verdict) ? "u" : {High: "h", Moderate: "m", Low: "l", "Very low": "v"}[n.certainty] || "v",
    cats: () => [["h", "High"], ["m", "Moderate"], ["l", "Low"], ["v", "Very low"], ["u", "Untested"]],
    col: k => k === "u" ? g3v("--untested") : G3_RAMP[g3Dark() ? "dark" : "light"]["hmlv".indexOf(k)]},
  topic: {name: "Topic (by meaning)", of: n => G3_TOPIC[n.i] != null ? "t" + G3_TOPIC[n.i] : null,
    cats: () => { const sz = {}; Object.values(G3_TOPIC).forEach(k => sz[k] = (sz[k] || 0) + 1); return Object.keys(sz).sort((a, b) => sz[b] - sz[a]).slice(0, 8).map(k => ["t" + k, D.kg.topics.labels[k]]); }, other: "smaller topics"},
  cell: {name: "Cell type", of: n => n.type === "cell" ? (n.id === "cell:All" ? "several" : G3_LINEAGE[n.label] || "several") : n.type === "claim" ? g3Lineage(g3Claim(n)?.cell_types) : null,
    cats: () => [...new Set(Object.values(G3_LINEAGE))].map(x => [x, x]), other: "all or several cell types"},
  region: {name: "Brain region", of: g3RegionGroup, cats: () => ["midbrain", "basal ganglia", "cortex", "limbic", "brainstem", "cerebellum", "whole brain"].map(x => [x, x]), other: "several regions"},
  theme: {name: "Biological theme", of: n => n.type === "theme" ? n.label : n.type === "claim" ? (g3First(g3Claim(n)?.themes) || null) : null, cats: () => g3Ranked(n => g3First(g3Claim(n)?.themes), 8).map(x => [x, x]), other: "other themes"},
  paper: {name: "Source paper", of: n => n.type === "paper" ? n.id.slice(6) : n.type === "claim" ? n.paper : null,
    cats: () => ["this-study", ...g3Ranked(n => n.paper, 8).filter(p => p !== "this-study")].slice(0, 8).map(p => [p, p === "this-study" ? "This study" : (KG.byId["paper:" + p]?.label || p)]), other: "other papers"},
  origin: {name: "Published or this study", of: n => n.type === "claim" ? (n.origin === "finding" ? "f" : "p") : null, cats: () => [["p", "Published claim"], ["f", "Finding of this study"]]},
  retest: {name: "Re-tests in other datasets", of: n => n.type === "claim" ? G3_RT[n.i] : null,
    cats: () => [["rep", "Mostly reproduced (2/3 or more)"], ["mix", "Mixed"], ["fail", "Mostly not reproduced"], ["dir", "Direction only"], ["none", "Not re-tested"]],
    col: k => ({rep: g3v("--good"), mix: g3v("--warn"), fail: g3v("--crit"), dir: g3Slot(0), none: g3v("--untested")})[k]},
  kind: {name: "Kind of claim", of: n => g3Of(n, c => G3_KIND[c.claim_type] || "other"),
    cats: () => ["Cell composition", "Gene expression", "Pathways and programmes", "Genetic risk", "Cell states", "Pathology association", "Cell communication", "Trajectory"].map(x => [x, x]), other: "other kinds"},
  direction: {name: "Direction of the effect", of: n => g3Of(n, c => /^(up|enriched|associated_pos)$/.test(c.direction) ? "up" : /^(down|depleted|associated_neg)$/.test(c.direction) ? "down" : c.direction === "exists" ? "ex" : "other"),
    cats: () => [["down", "Lower / depleted"], ["up", "Higher / enriched"], ["ex", "A state exists"]], other: "no direction"},
  contrast: {name: "Comparison", of: n => g3Of(n, c => G3_CONTRAST[c.contrast_kind] || "other"),
    cats: () => ["Disease vs control", "Within disease", "Stage or severity", "Ageing", "Genotype", "Other donor groups"].map(x => [x, x]), other: "not stated"},
  assay: {name: "Assay", of: n => g3Of(n, c => /^spatial/.test(c.assay) ? "Spatial" : /ATAC/.test(c.assay) ? "Chromatin (ATAC)" : ({snRNA: "snRNA-seq", "multiome-RNA": "Multiome RNA", imaging: "Imaging"})[c.assay] || "other"),
    cats: () => ["snRNA-seq", "Multiome RNA", "Chromatin (ATAC)", "Spatial", "Imaging"].map(x => [x, x])},
  centrality: {name: "Weight in its paper", of: n => g3Of(n, c => c.centrality || null),
    cats: () => [["headline", "Headline"], ["main", "Main result"], ["secondary", "Secondary"]], col: k => G3_RAMP[g3Dark() ? "dark" : "light"][{headline: 0, main: 1, secondary: 2}[k]]},
};
function g3Cats() { const sc = G3_SCHEMES[G3.scheme]; if (!sc._cats) { sc._cats = sc.cats(); sc._idx = Object.fromEntries(sc._cats.map(([k], i) => [k, i])); } return sc; }
function g3Cat(n) { const sc = g3Cats(), k = sc.of(n); return k == null ? null : (k in sc._idx ? k : "other"); }  // null = not classified by this scheme
function g3CatCol(k) { const sc = g3Cats(); return k == null || k === "other" ? g3v("--none") : sc.col ? sc.col(k) : g3Slot(sc._idx[k]); }

function g3Load() {
  if (G3.lib) return G3.lib;
  G3.lib = new Promise((ok, fail) => { const s = document.createElement("script"); s.src = G3_LIB; s.onload = () => ok(window.ForceGraph3D); s.onerror = () => { G3.lib = null; fail(new Error("load")); }; document.head.appendChild(s); });
  return G3.lib;
}
function g3Data() {
  const nodes = KG.nodes.map(n => ({...n, deg: KG.adj[n.i].length}));
  const links = KG.edges.map(([s, t, rel, a], k) => ({source: s, target: t, rel, a, k, g: g3EdgeGroup(rel)}))
    .concat((D.kg.similar || []).map(([s, t, w], j) => ({source: s, target: t, rel: "similar", a: {}, w, g: "similar", k: G3_E0 + j})));
  return {nodes, links};
}
function g3LinkStrength(l) {
  if (G3.mode === "meaning") return l.g === "similar" ? 0.6 * l.w : l.rel === "tested_in" ? 0 : (l.source.type === "claim" && l.target.type === "claim") ? 0 : 0.03;
  return l.g === "similar" ? 0 : l.rel === "tested_in" ? 0.01 : l.rel === "has_theme" ? 0.02 : 0.25;
}
function g3NodeShown(n) { if (G3_HIDDEN.has(n.type) || G3.hideT.has(n.type)) return false; if (!G3.hideC.size) return true; const k = g3Cat(n); return !(k != null && G3.hideC.has(k)); }
function g3LinkShown(l) {
  if (!g3NodeShown(l.source) || !g3NodeShown(l.target)) return false;
  if (G3.path) return G3.path.links.has(l.k);
  if (G3.near) return G3.near.has(l.source.i) && G3.near.has(l.target.i) && (l.source.i === G3.focus.i || l.target.i === G3.focus.i) && (l.g !== "similar" || !G3.hideE.has("similar"));
  return !G3.hideE.has(l.g);
}
function g3NodeColor(n) {
  const c = G3.scheme === "type" ? (n.type in Object.fromEntries(g3Cats()._cats) ? g3Slot(g3Cats()._idx[n.type]) : g3v("--none")) : g3CatCol(g3Cat(n));
  const lit = G3.path ? G3.path.nodes.has(n.i) : G3.near ? G3.near.has(n.i) : true;
  return lit ? c : g3Mix(c, g3v("--bg"), 0.85);
}
function g3LinkColor(l) {
  if (G3.path) return g3v("--accent");
  const r = l.rel, a = l.a || {};
  return l.g === "similar" ? g3v("--accent") : /^(supports|supports_statement|establishes|consistent_with)$/.test(r) ? g3v("--good") : /^(opposes_statement|contrasts_with)$/.test(r) ? g3v("--crit")
    : r === "tested_in" ? ({reproduced: g3v("--good"), contradicted: g3v("--crit")}[a.outcome] || g3v("--muted")) : g3v("--muted");
}
const g3Strong = l => /^(supports_statement|opposes_statement|establishes|supports|contrasts_with)$/.test(l.rel) || (l.rel === "tested_in" && l.a?.outcome === "contradicted");
function g3LinkWidth(l) {
  if (G3.path) return G3.path.links.has(l.k) ? 1.6 : 0;
  if (G3.focus) return (l.source.i === G3.focus.i || l.target.i === G3.focus.i) ? 0.5 : 0;
  return g3Strong(l) ? 0.35 : 0;
}
function g3Size(n) {
  const base = n.type === "claim" ? ({High: 3.2, Moderate: 2.3, Low: 1.6, "Very low": 1.1}[n.certainty] || 1.1) * (/Untested/.test(n.verdict) ? 0.7 : 1) : 1.5 + Math.sqrt(n.deg) * 0.9;
  return base * (G3.focus && n.i === G3.focus.i ? 3 : G3.path && G3.path.nodes.has(n.i) ? 2 : 1);
}
const g3Name = n => n.type === "claim" ? n.id.slice(6) : n.type === "statement" ? (n.short || n.label) : n.label;
const g3Labelled = n => G3.path ? G3.path.nodes.has(n.i) : G3.near ? G3.near.has(n.i) && (n.type !== "claim" || n === G3.focus || G3.near.size < 40)
  : G3.labels && (n.type === "statement" || n.type === "background");

// ---- path finder: cheapest paths where entering a record costs 1 + log10(its links), so specific links beat hubs (as kg.Graph.paths).
// Steps run over drawn records only, through the store's links and the similar-in-meaning links (ids KG.edges.length + j).
const G3_E0 = KG.edges.length;
const G3_SIMADJ = (() => { const m = {}; (D.kg.similar || []).forEach(([s, t], j) => { (m[s] ||= []).push([t, G3_E0 + j]); (m[t] ||= []).push([s, G3_E0 + j]); }); return m; })();
const g3Edge = e => e < G3_E0 ? KG.edges[e] : [...D.kg.similar[e - G3_E0].slice(0, 2), "similar in meaning", {}];
const g3Adj = u => KG.adj[u].map(e => { const [s, t] = KG.edges[e]; return [s === u ? t : s, e]; }).concat(G3_SIMADJ[u] || []);
function g3Paths(a, b, k = 3, maxHops = 6) {
  const out = [], banned = new Set();
  for (let r = 0; r < k; r++) {
    const best = new Map([[a, 0]]), prev = new Map(), hops = new Map([[a, 0]]), done = new Set(); let found = false;
    while (true) {
      let u = -1, bu = Infinity; best.forEach((c, v) => { if (!done.has(v) && c < bu) { bu = c; u = v; } });
      if (u < 0) break; done.add(u); if (u === b) { found = true; break; }
      if (hops.get(u) >= maxHops || (u !== a && banned.has(u))) continue;
      g3Adj(u).forEach(([v, e]) => { if (done.has(v) || G3_HIDDEN.has(KG.nodes[v].type)) return;
        const c = bu + 1 + (v === b ? 0 : Math.log10(Math.max(KG.adj[v].length, 1)));
        if (c < (best.get(v) ?? Infinity)) { best.set(v, c); prev.set(v, [u, e]); hops.set(v, hops.get(u) + 1); } });
    }
    if (!found) break;
    const p = []; let v = b; while (v !== a) { const [u, e] = prev.get(v); p.unshift([u, e, v]); v = u; }
    out.push(p); const mids = p.map(([u]) => u).filter(x => x !== a); if (!mids.length) break; mids.forEach(x => banned.add(x));
  }
  return out;
}
function g3SetPath(from, to) {
  const ps = g3Paths(from.i, to.i), nodes = new Set([from.i, to.i]), links = new Set();
  ps.forEach(p => p.forEach(([u, e, v]) => { nodes.add(u); nodes.add(v); links.add(e); }));
  G3.path = {from, to, ps, nodes, links}; G3.focus = null; G3.near = null; G3.pick = false;
  g3Refresh(false);
  if (ps.length) G3.fg.zoomToFit(1200, 80, n => nodes.has(n.i));
}

// ---- panel, card
function g3Panel() {
  const counts = KG.nodes.reduce((m, n) => (m[n.type] = (m[n.type] || 0) + 1, m), {});
  const ecounts = {}; KG.edges.forEach(([, , rel]) => { const g = g3EdgeGroup(rel); ecounts[g] = (ecounts[g] || 0) + 1; }); ecounts.similar = (D.kg.similar || []).length;
  const sc = g3Cats(), cc = {}; KG.nodes.forEach(n => { const k = g3Cat(n); if (k != null) cc[k] = (cc[k] || 0) + 1; });
  const cats = sc._cats.concat(cc.other ? [["other", sc.other || "other"]] : []);
  return `<div class="g3top"><a href="#graph">← ${esc(NOUN_C)}</a><b>Knowledge graph · 3D</b></div>
    <input id="g3q" class="f" placeholder="${G3.pick ? "Pick the second record…" : "Find a record and fly to it…"}" value="${esc(G3.q)}" autocomplete="off"><div id="g3hits"></div>
    <div class="g3seg">Layout <button data-g3mode="network" class="${G3.mode === "network" ? "on" : ""}" title="Claims from the same paper, cell type, region and genes sit together">By context</button><button data-g3mode="meaning" class="${G3.mode === "meaning" ? "on" : ""}">By meaning</button></div>
    <label class="g3row">Colour by <select id="g3scheme">${Object.entries(G3_SCHEMES).map(([k, s]) => `<option value="${k}"${G3.scheme === k ? " selected" : ""}>${esc(s.name)}</option>`).join("")}</select></label>
    <div class="g3legend">${cats.map(([k, t]) => `<label class="g3row" title="Show or hide"><input type="checkbox" data-g3c="${esc(k)}"${G3.hideC.has(k) ? "" : " checked"}><i style="background:${k === "other" ? g3v("--none") : G3.scheme === "type" ? g3Slot(sc._idx[k]) : g3CatCol(k)}"></i>${esc(t)} <span>${cc[k] || 0}</span></label>`).join("")}
      ${G3.scheme !== "type" ? `<div class="g3note">Records this colouring does not classify are grey.</div>` : ""}</div>
    <details><summary>Record types</summary>${G3_TYPES.map(t => `<label class="g3row"><input type="checkbox" data-g3t="${t}"${G3.hideT.has(t) ? "" : " checked"}>${esc(KG_TYPE[t])} <span>${counts[t] || 0}</span></label>`).join("")}</details>
    <details><summary>Links</summary>${Object.entries(G3_EDGE).map(([g, t]) => `<label class="g3row"><input type="checkbox" data-g3e="${g}"${G3.hideE.has(g) ? "" : " checked"}>${esc(t)} <span>${ecounts[g] || 0}</span></label>`).join("")}
      <div class="g3note"><i style="background:${g3v("--good")}"></i> supports / reproduced · <i style="background:${g3v("--crit")}"></i> opposes / contradicted · thicker lines: links to consensus statements and contradictions</div></details>
    <label class="g3row"><input type="checkbox" id="g3lab"${G3.labels ? " checked" : ""}> Record labels</label>
    <label class="g3row"><input type="checkbox" id="g3tlab"${G3.topicLabels ? " checked" : ""}> Topic labels <span>${G3.mode === "meaning" ? "" : "by-meaning layout"}</span></label>
    <label class="g3row"><input type="checkbox" id="g3rot"${G3.rotate ? " checked" : ""}> Rotate when idle</label>
    <div class="g3seg"><button id="g3fit">Fit view</button>${G3.dl ? `<button id="g3shot">Save image</button>` : ""}</div>
    <p class="g3help">Drag to rotate · scroll or pinch to zoom · right-drag to pan · click a record to focus it · Esc or click empty space to clear. Larger claims have more certain ratings. Papers, datasets, genes, cell types, regions and themes are not drawn: colour by them instead (genes are listed on each claim).</p>`;
}
function g3Card() {
  if (G3.path) {
    const {from, to, ps} = G3.path;
    return `<button class="g3x" id="g3clear" aria-label="Close">×</button><div class="sub">How these connect</div>
      <div style="font-weight:600;margin:2px 0 6px">${esc(g3Name(from))} → ${esc(g3Name(to))}</div>
      ${ps.length ? ps.map((p, i) => `<div class="g3path"><div class="sub">Path ${i + 1} · ${p.length} step${p.length > 1 ? "s" : ""}</div>${p.map(([u, e, v], j) => {
        const [s, , rel, a] = g3Edge(e), fwd = s === u || rel === "similar in meaning", U = KG.nodes[u], V = KG.nodes[v];
        return `${j === 0 ? `<a class="chip" data-g3go="${esc(U.id)}">${esc(g3Name(U).slice(0, 40))}</a>` : ""}<div class="g3step">${fwd ? "" : "← "}${esc(rel.replace(/_/g, " "))}${fwd ? " →" : ""}${a?.outcome ? " (" + esc(a.outcome.replace("_", " ")) + ")" : ""}</div><a class="chip" data-g3go="${esc(V.id)}" data-tip="${esc(kgTip(V))}">${esc(g3Name(V).slice(0, 40))}</a>`; }).join("")}</div>`).join("")
        : `<p class="sub">No path within 6 steps through claims, consensus statements, reference knowledge and similar-in-meaning links.</p>`}`;
  }
  const f = G3.focus; if (!f) return G3.pick ? "" : "";
  const nb = {}; KG.adj[f.i].forEach(k => { const [s, t, rel, a] = KG.edges[k]; const v = KG.nodes[s === f.i ? t : s]; if (!G3_HIDDEN.has(v.type) && !G3.hideT.has(v.type)) (nb[rel] ||= []).push([v, a]); });
  (D.kg.similar || []).forEach(([s, t]) => { if (s === f.i || t === f.i) (nb["similar in meaning"] ||= []).push([KG.nodes[s === f.i ? t : s], {}]); });
  const page = kgPage(f), tp = G3_TOPIC[f.i];
  return `<button class="g3x" id="g3clear" aria-label="Clear focus">×</button><div class="sub">${esc(KG_TYPE[f.type])}${f.type === "claim" ? " · " + esc(f.id.slice(6)) : ""}</div>
    <div style="font-weight:600;margin:2px 0 6px">${esc(f.label)}</div>${f.type === "claim" ? `<div>${ratingBadge(f)}</div>` : f.verdict ? `<span class="badge">${esc(f.verdict)}</span>` : ""}
    ${f.type === "claim" && C[f.id.slice(6)] ? (c => `<div class="sub" style="margin-top:4px">${esc([split(c.cell_types).join(", "), split(c.regions).join(", "), KG.byId["paper:" + c.paper]?.label || c.paper].filter(Boolean).join(" · "))}</div>${split(c.genes).length ? `<div class="sub" style="margin-top:2px">Genes: ${esc(split(c.genes).slice(0, 20).join(", "))}${split(c.genes).length > 20 ? " …" : ""}</div>` : ""}`)(C[f.id.slice(6)]) : ""}
    ${tp != null ? `<div class="sub" style="margin-top:4px">Topic: ${esc(D.kg.topics.labels[tp])}</div>` : ""}
    <div class="g3seg" style="flex-wrap:wrap">${page ? `<a href="${page}">Open its page →</a>` : ""}<button id="g3pathbtn">${G3.pick ? "Pick the second record…" : "Find how it connects to…"}</button></div>
    ${Object.entries(nb).sort((a, b) => b[1].length - a[1].length).map(([rel, vs]) => `<details${vs.length <= 6 ? " open" : ""}><summary>${esc(rel.replace(/_/g, " "))} <span class="sub">${vs.length}</span></summary>${vs.slice(0, 80).map(([v, a]) => `<a class="chip" data-g3go="${esc(v.id)}">${v.type === "claim" ? `<i style="display:inline-block;width:7px;height:7px;border-radius:50%;background:${G3_SCHEMES.verdict.col(G3_SCHEMES.verdict.of(v))}"></i> ` : ""}${esc(g3Name(v).slice(0, 40))}${a.outcome ? " · " + esc(a.outcome.replace("_", " ")) : ""}</a>`).join("")}</details>`).join("")}`;
}
function g3Refresh(reheat) {
  const fg = G3.fg; if (!fg) return; G3V = {};
  $("#g3panel").innerHTML = g3Panel(); $("#g3card").innerHTML = g3Card(); $("#g3card").style.display = G3.focus || G3.path ? "block" : "none";
  $("#g3pick").style.display = G3.pick ? "block" : "none";
  fg.backgroundColor(g3v("--bg")).nodeVal(g3Size).nodeColor(g3NodeColor).nodeVisibility(g3NodeShown).linkVisibility(g3LinkShown).linkColor(g3LinkColor).linkWidth(g3LinkWidth)
    .linkOpacity(G3.path || G3.near ? 0.8 : 0.18);
  g3BuildLabels();
  if (reheat) { fg.d3Force("link").strength(g3LinkStrength); fg.d3ReheatSimulation(); }
}

// ---- labels: records (off at start) and topics; greedy placement so labels never overlap
function g3BuildLabels() {
  const box = $("#g3labels"); if (!box || !G3.fg) return;
  const nodes = G3.fg.graphData().nodes, ns = nodes.filter(n => g3NodeShown(n) && g3Labelled(n));
  const tops = G3.topicLabels && G3.mode === "meaning" ? (D.kg.topics?.labels || []).map((t, k) => ({k, t, m: nodes.filter(n => G3_TOPIC[n.i] === k)})) : [];
  box.innerHTML = tops.map(o => `<span class="topic" data-k="${o.k}">${esc(o.t)}</span>`).join("") + ns.map(n => `<span data-i="${n.i}"${n === G3.focus ? ' class="on"' : ""}>${esc(g3Name(n).length > 34 ? g3Name(n).slice(0, 33) + "…" : g3Name(n))}</span>`).join("");
  G3.lab = tops.map(o => ({topic: o, el: box.querySelector(`[data-k="${o.k}"]`), pri: 1e6 + o.m.length, w: o.t.length * 7.6 + 16, h: 22}))
    .concat(ns.map(n => ({n, el: box.querySelector(`[data-i="${n.i}"]`), pri: (n === G3.focus ? 2e6 : 0) + n.deg, w: Math.min(34, g3Name(n).length) * 6.6 + 12, h: 17})));
  G3.lab.sort((a, b) => b.pri - a.pri);
}
function g3Tick() {
  if (!G3.fg || $("#g3").style.display === "none") return;
  const fg = G3.fg, cam = fg.camera(), e = cam.matrixWorld.elements, dir = [-e[8], -e[9], -e[10]], cp = cam.position, placed = [];
  const ctr = fg.controls?.(); if (ctr) { ctr.autoRotate = G3.rotate && !G3.focus && !G3.path && Date.now() - G3.lastInput > 6000; ctr.autoRotateSpeed = 0.6; }
  (G3.lab || []).forEach(L => {
    let x, y, z;
    if (L.topic) { const m = L.topic.m.filter(n => n.x != null && g3NodeShown(n)); if (!m.length) { L.el.style.display = "none"; return; }
      x = m.reduce((s, n) => s + n.x, 0) / m.length; y = m.reduce((s, n) => s + n.y, 0) / m.length; z = m.reduce((s, n) => s + n.z, 0) / m.length; }
    else { if (L.n.x == null) return; ({x, y, z} = L.n); }
    const front = (x - cp.x) * dir[0] + (y - cp.y) * dir[1] + (z - cp.z) * dir[2];
    if (front <= 0) { L.el.style.display = "none"; return; }
    const p = fg.graph2ScreenCoords(x, y, z), r = [p.x - L.w / 2, p.y - L.h * 1.5, p.x + L.w / 2, p.y - L.h * 0.5];
    if (r[2] < 0 || r[0] > innerWidth || r[3] < 0 || r[1] > innerHeight || placed.some(q => r[0] < q[2] && r[2] > q[0] && r[1] < q[3] && r[3] > q[1])) { L.el.style.display = "none"; return; }
    placed.push(r); L.el.style.display = ""; L.el.style.transform = `translate(${p.x.toFixed(0)}px,${p.y.toFixed(0)}px) translate(-50%,-150%)`;
    L.el.style.opacity = L.topic ? "1" : Math.max(0.45, Math.min(1, 900 / front)).toFixed(2);
  });
  requestAnimationFrame(g3Tick);
}
function g3Focus(n, fly = true) {
  if (G3.pick && n && G3.focus && n.i !== G3.focus.i) { g3SetPath(G3.focus, n); return; }
  G3.pick = false; G3.path = null;
  G3.focus = n || null;
  G3.near = n ? new Set([n.i, ...KG.adj[n.i].map(k => { const [s, t] = KG.edges[k]; return s === n.i ? t : s; }),
    ...(!G3.hideE.has("similar") ? (D.kg.similar || []).filter(([s, t]) => s === n.i || t === n.i).map(([s, t]) => s === n.i ? t : s) : [])]) : null;
  const want = n ? "#graph3d/" + enc(n.id) : "#graph3d";
  if (location.hash !== want) history.replaceState(null, "", want);
  g3Refresh(false);
  if (n && fly && n.x != null) { const d = 140, r = Math.hypot(n.x, n.y, n.z) || 1; G3.fg.cameraPosition({x: n.x * (1 + d / r), y: n.y * (1 + d / r), z: n.z * (1 + d / r)}, n, 1200); }
}
async function show3d(id) {
  let el = $("#g3");
  if (!el) {
    el = document.createElement("div"); el.id = "g3";
    el.innerHTML = `<div id="g3canvas"></div><div id="g3labels"></div><aside id="g3panel"></aside><aside id="g3card"></aside><div id="g3pick">Click or search the record to connect to · <a id="g3pickx">cancel</a></div><div id="g3msg">Loading the 3D view…</div>`;
    document.body.appendChild(el);
    ["pointerdown", "wheel", "touchstart", "keydown"].forEach(ev => el.addEventListener(ev, () => G3.lastInput = Date.now(), {passive: true}));
  }
  el.style.display = "block"; document.body.style.overflow = "hidden";
  if (!G3.fg) {
    let F; try { F = await g3Load(); } catch (e) { $("#g3msg").innerHTML = `The 3D library could not be loaded (it comes from cdn.jsdelivr.net; this needs a network connection). <a href="#graph">Back to the graph page</a>`; return; }
    const fg = F({controlType: "orbit", rendererConfig: {antialias: true, alpha: false, preserveDrawingBuffer: true}})($("#g3canvas"));
    G3.fg = fg;
    fg.width(innerWidth).height(innerHeight).graphData(g3Data()).nodeId("i").nodeRelSize(3).nodeResolution(12).nodeOpacity(0.95)
      .nodeLabel(n => `<div style="background:${g3v("--panel")};color:${g3v("--ink")};border:1px solid ${g3v("--line")};border-radius:8px;padding:6px 9px;max-width:340px;font:12.5px/1.4 -apple-system,sans-serif">${kgTip(n)}${G3_TOPIC[n.i] != null ? `<br><span style="color:${g3v("--muted")}">Topic: ${esc(D.kg.topics.labels[G3_TOPIC[n.i]])}</span>` : ""}</div>`)
      .linkResolution(4).enableNodeDrag(false).showNavInfo(false).warmupTicks(140).cooldownTicks(160)
      .onNodeClick(n => g3Focus(n)).onBackgroundClick(() => { if (!G3.pick) g3Focus(null); });
    fg.d3Force("link").strength(g3LinkStrength).distance(l => l.g === "similar" ? 20 : /^(names_gene|has_theme|in_region|about_cell_type)$/.test(l.rel) ? 45 : 35);
    fg.d3Force("charge").strength(-28).distanceMax(400);
    addEventListener("resize", () => G3.fg && $("#g3").style.display !== "none" && G3.fg.width(innerWidth).height(innerHeight));
    $("#g3msg").style.display = "none";
    g3Refresh(false); requestAnimationFrame(g3Tick);
  } else { G3.fg.resumeAnimation(); requestAnimationFrame(g3Tick); g3Refresh(false); }
  const n = id && !G3_HIDDEN.has(KG.byId[id]?.type) ? KG.byId[id] : null;
  if (n && n !== G3.focus) { const go = () => g3Focus(G3.fg.graphData().nodes[n.i]); G3.fg.graphData().nodes[n.i].x == null ? setTimeout(go, 300) : setTimeout(go, 50); }
}
function hide3d() { const el = $("#g3"); if (el && el.style.display !== "none") { el.style.display = "none"; document.body.style.overflow = ""; G3.fg?.pauseAnimation(); } }
// Save image: in claude.ai through the `downloads` capability (the viewer confirms); as a plain link in the local file.
G3.dl = window.claude?.use ? undefined : "local";
if (window.claude?.use) claude.use("downloads").then(d => { G3.dl = d; if (G3.fg) g3Refresh(false); }, () => { G3.dl = null; });
async function g3Shot() {
  const fg = G3.fg; if (!fg || !G3.dl) return;
  fg.renderer().render(fg.scene(), fg.camera());
  const blob = await new Promise(ok => fg.renderer().domElement.toBlob(ok, "image/png"));
  if (!blob) return;
  if (G3.dl === "local") { const a = document.createElement("a"); a.href = URL.createObjectURL(blob); a.download = "pd_knowledge_graph.png"; document.body.appendChild(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 5000); return; }
  try { await G3.dl.save({filename: "pd_knowledge_graph.png", data: blob}); }
  catch (e) { if (["unavailable", "not_granted", "capability_disabled", "capability_removed"].includes(e?.code)) { G3.dl = null; g3Refresh(false); } }
}
pages.graph3d = () => "";
document.addEventListener("input", e => {
  if (e.target.id !== "g3q") return; G3.q = e.target.value; const q = G3.q.trim().toLowerCase();
  $("#g3hits").innerHTML = q.length < 2 ? "" : KG.nodes.filter(n => !G3_HIDDEN.has(n.type) && (n.id.toLowerCase().includes(q) || n.label.toLowerCase().includes(q))).sort((a, b) => (a.type === "claim") - (b.type === "claim") || KG.adj[b.i].length - KG.adj[a.i].length)
    .slice(0, 10).map(n => `<a class="chip" data-g3go="${esc(n.id)}">${esc(g3Name(n).slice(0, 44))} <small style="color:var(--muted)">${esc(KG_TYPE[n.type])}</small></a>`).join("") || `<span class="sub">No matches</span>`;
});
document.addEventListener("click", e => {
  const go = e.target.closest("[data-g3go]"); if (go && G3.fg) { const n = KG.byId[go.dataset.g3go]; if (n && !G3_HIDDEN.has(n.type)) { G3.hideT.delete(n.type); G3.q = ""; g3Focus(G3.fg.graphData().nodes[n.i]); } return; }
  const m = e.target.closest("[data-g3mode]"); if (m) { G3.mode = m.dataset.g3mode; if (G3.mode === "meaning") G3.hideE.delete("similar"); else G3.hideE.add("similar"); g3Refresh(true); return; }
  if (e.target.id === "g3clear") { G3.path = null; g3Focus(null); }
  if (e.target.id === "g3pathbtn") { G3.pick = !G3.pick; g3Refresh(false); }
  if (e.target.id === "g3pickx") { G3.pick = false; g3Refresh(false); }
  if (e.target.id === "g3fit" && G3.fg) G3.fg.zoomToFit(1000, 40, g3NodeShown);
  if (e.target.id === "g3shot") g3Shot();
});
document.addEventListener("change", e => {
  const t = e.target.dataset?.g3t, g = e.target.dataset?.g3e, c = e.target.dataset?.g3c;
  if (t) { e.target.checked ? G3.hideT.delete(t) : G3.hideT.add(t); g3Refresh(false); }
  if (g) { e.target.checked ? G3.hideE.delete(g) : G3.hideE.add(g); g3Refresh(false); }
  if (c) { e.target.checked ? G3.hideC.delete(c) : G3.hideC.add(c); g3Refresh(false); }
  if (e.target.id === "g3scheme") { G3.scheme = e.target.value; G3.hideC.clear(); g3Refresh(false); }
  if (e.target.id === "g3lab") { G3.labels = e.target.checked; g3BuildLabels(); }
  if (e.target.id === "g3tlab") { G3.topicLabels = e.target.checked; g3BuildLabels(); }
  if (e.target.id === "g3rot") G3.rotate = e.target.checked;
});
document.addEventListener("keydown", e => { if (e.key === "Escape" && $("#g3")?.style.display !== "none" && (G3.focus || G3.path || G3.pick)) { G3.pick = false; G3.path = null; g3Focus(null); } });

