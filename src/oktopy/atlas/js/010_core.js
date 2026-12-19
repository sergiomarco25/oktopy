const D = /*__DATA__*/null;
// field wording (config [atlas], oktopy.atlas); tables a field does not have are empty, and their sections and
// pages are left out: a field without biology tables gets an atlas of its claims, tests, datasets and genes
const F = D.field || {};
const NOUN = F.noun || "atlas", NOUN_C = NOUN[0].toUpperCase() + NOUN.slice(1);  // what the page calls itself
if (D.genes_cols) { const c = D.genes_cols, ks = Object.keys(c); D.genes = c.gene.map((_, i) => Object.fromEntries(ks.map(k => [k, c[k][i]]))); delete D.genes_cols; }
for (const [k, v] of Object.entries({prog: [], comp: [], region: [], spec: [], gen: [], het: [], themes: [], genes: [], gsea: [],
  anat: [], sites: {}, programmes: {}, links: {}, background: [], statements: [], relations: [], cell_order: ["ALL"]})) if (D[k] == null) D[k] = v;
// the tabs: each page file may add its own with navAdd(view, label, order, hidden); the router draws them in order
const NAV = [];
function navAdd(v, label, o, off = false, href = null) { NAV.push({v, label, o, off: !!off, href}); }
const NAV_OFF = {summary: !D.synthesis, programmes: !D.prog.length, consensus: !D.statements.length, papers: !(D.manuscripts || D.papers_href), regions: !(D.region || []).length};
[["home", "Home", 10], ["summary", "Story", 20], ["consensus", "Consensus", 30], ["claims", "Claims", 40], ["papers", "Papers", 50],
 ["datasets", "Datasets", 60], ["cells", "Cell types", 70], ["genes", "Genes", 80], ["programmes", "Programmes", 90], ["regions", "Regions", 100],
 ["methods", "Methods", 170], ["ask", "Ask", 180], ["graph", "Graph", 190]].forEach(([v, l, o]) => navAdd(v, l, o, NAV_OFF[v]));
const GCONS = D.gene_contrasts || [], geneState = {con: (D.gene_contrasts || [])[0]?.code || null};  // pooled DE per comparison (oktopy atlas gene_meta)
const CASES = F.disease || "cases", MAIN = F.main_contrast || "case_vs_control";
// ------------------------------------------------------------------ indexes
const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
const enc = s => encodeURIComponent(s);
const $ = s => document.querySelector(s);
const split = s => (s || "").split(";").map(x => x.trim()).filter(Boolean);
const C = Object.fromEntries(D.claims.map(c => [c.id, c]));
const DS = Object.fromEntries(D.datasets.map(d => [d.dataset, d]));
const P = Object.fromEntries(D.papers.map(p => [p.id, p]));
const ST = Object.fromEntries(D.statements.map(s => [s.statement_id, s]));
const EV_C = {}, EV_D = {};
for (const e of D.evidence) { (EV_C[e.c] ??= []).push(e); (EV_D[e.d] ??= []).push(e); }
// group comparisons ([groups], oktopy.groups) and the other species' tests ([tests] cross_species): shown on the
// claim page and as hatched cells of the claims matrix; never counted in the claim's own rating, summaries or the
// dataset pages
const GRPD = D.groups || {};
if (Array.isArray(GRPD.by)) GRPD.by = Object.fromEntries(GRPD.by.map(k => [k, k]));
const SPT_C = {};
for (const e of (GRPD.species_tests || [])) (SPT_C[e.c] ??= []).push(e);
// the support score's rating in the other species ([tests] cross_species with [rating] scheme = "score"): one per
// target model, shown beside the claim's own rating and never merged into it
const SPR_C = {}, RGR_C = {}, RGT_C = {};
for (const r of (GRPD.species_rating || [])) (SPR_C[r.c] ??= []).push(r);
// [rating] region_scope = "claimed": a claim is rated in the region(s) it names; each other region it was tested in
// gets a rating of its own (RGR_C), from one test per dataset and region (RGT_C), to show whether the claim extends
const REGION_SCOPE = !!GRPD.region_scope;
for (const r of (GRPD.region_rating || [])) (RGR_C[r.c] ??= []).push(r);
for (const e of (GRPD.region_tests || [])) (RGT_C[e.c] ??= []).push(e);
const scoreTxt = r => r.score != null && r.score !== "" && !isNaN(+r.score) ? ` ${Math.round(+r.score)}` : "";
const scTag = (r, kind) => `<span class="sptag" title="Tested in ${esc(r.target)} (${kind}, rated apart): ${esc(r.verdict)}${scoreTxt(r) ? `, support score${scoreTxt(r)}` : ""}, ${r.k} dataset${r.k == 1 ? "" : "s"}"><i style="background:${VCOL(r.verdict)}"></i>${esc(r.target)}${scoreTxt(r)}</span>`;
const spMini = c => [...(RGR_C[c.id] || []).map(r => scTag(r, "other region")), ...(SPR_C[c.id] || []).map(r => scTag(r, "other species"))].join("");
const hasScope = c => !!(SPR_C[c.id] || RGR_C[c.id]);
const SPT_INF = e => e && e.o !== "not_testable" && e.z != null;
const GRP_OF = {}, GDIFF_OF = {};
for (const g of (GRPD.group || [])) ((GRP_OF[g.claim_id] ??= {})[g.grouping] ??= {})[g.grp] = g;
for (const g of (GRPD.diff || [])) (GDIFF_OF[g.claim_id] ??= {})[g.grouping] = g;
const testState = {by: ""};
const DSORDER = D.datasets.map(d => d.dataset);
const PROG = D.programmes;
const pname = p => PROG[p]?.name || p;
const CELLS = D.cell_order;
const cname = c => c === "ALL" ? "All cells" : c;
const TESTS = Object.assign({age: "Correlation with age (Fisher z)", "post-mortem interval": "Correlation with post-mortem interval (Fisher z)"}, D.contrast_labels || {});
const OUT = {reproduced: ["Reproduced", "var(--good)"], direction_only: ["Same direction only", "var(--warn)"], not_reproduced: ["Not reproduced", "var(--none)"],
  contradicted: ["Contradicted", "var(--crit)"], not_testable: ["Not testable", "var(--untested)"]};
const OUTK = Object.keys(OUT);
const pct = (a, b) => b ? Math.round(100 * a / b) : 0;
const f2 = v => v == null || isNaN(v) ? "–" : (+v).toFixed(2);
const fp = p => p == null ? "–" : p < 1e-4 ? p.toExponential(1) : (+p).toPrecision(2);
const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
function hex2rgb(h) { h = h.replace("#", ""); if (h.length === 3) h = h.split("").map(x => x + x).join(""); const n = parseInt(h, 16); return [n >> 16 & 255, n >> 8 & 255, n & 255]; }
function mix(a, b, t) { const x = hex2rgb(a), y = hex2rgb(b); return "rgb(" + x.map((v, i) => Math.round(v + (y[i] - v) * t)).join(",") + ")"; }
function divColor(v, max) { if (v == null || isNaN(v)) return css("--untested"); const t = Math.max(-1, Math.min(1, v / max)); return t < 0 ? mix(css("--mid"), css("--neg"), -t) : mix(css("--mid"), css("--pos"), t); }
function signColor(v) { return v < 0 ? css("--neg") : css("--pos"); }
const tip = (title, rows) => `<b>${esc(title)}</b>` + (rows || []).filter(Boolean).map(r => `<br>${r}`).join("");
const attr = (t, h) => (t ? ` data-tip="${esc(t)}"` : "") + (h ? ` data-href="${esc(h)}"` : "");
// a small (i) after a term, opening its entry on the glossary page (#glossary/<term>; oktopy.glossary)
const info = (term, label) => `<a class="info" href="#glossary/${encodeURIComponent(term)}" title="${label ? String(label).replace(/"/g, "&quot;") : "What does this mean?"}" aria-label="What is ${term.replace(/_/g, " ")}?">i</a>`;
const VORDER = ["Supported", "Supported (no effect)", "Likely supported", "Partly supported", "No effect", "Inconclusive", "Likely not", "Contradicted", "Untested"];
const CORDER = ["High", "Moderate", "Low", "Very low"];
const VCOL = v => /^Likely supported/.test(v) ? "var(--likely)" : /^Likely not/.test(v) ? "var(--unlikely)" : /^Supported/.test(v) ? "var(--good)" : /Partly/.test(v) ? "var(--partly)" : /Contradicted/.test(v) ? "var(--crit)" : /Untested/.test(v) || !v ? "var(--untested)" : "var(--none)";
const certDots = c => { const n = 4 - Math.max(0, CORDER.indexOf(c)); return `<span class="cdots" title="${esc(c || "")} certainty">${[0, 1, 2, 3].map(i => `<i class="${i < n ? "on" : ""}"></i>`).join("")}</span>`; };
const tierOf = c => `${c.verdict || "Untested"} · ${(c.certainty || "Very low").toLowerCase()}`;
const ratingBadge = c => `<span class="badge" style="white-space:nowrap"><i style="background:${VCOL(c.verdict)}"></i>${esc(c.verdict || "Untested")}</span> ${certDots(c.certainty || "Very low")}`;
const isF = c => c.origin === "finding";
const originBadge = c => (isF(c) ? `<span class="pill" style="font-size:11px">This study</span> ` : "") + spBadge(c);
const ratingScore = c => (VORDER.indexOf(c.verdict || "Untested") + 1) * 10 + CORDER.indexOf(c.certainty || "Very low");
// species split ([tests] match_species): claims, consensus statements and datasets grouped by species
const SPLIT = !!D.species_split;
const SPN = {human: "Human", mouse: "Mouse", rat: "Rat", macaque: "Macaque", across: "Across species"};
const spName = s => SPN[s] || s;
const spOfC = c => split(c.organisms);
const spOfD = d => /mus musculus|mouse/i.test(d.organism || "") ? "mouse" : /rattus|\brat\b/i.test(d.organism || "") ? "rat" : /macac/i.test(d.organism || "") ? "macaque" : "human";
const SPECIES = SPLIT ? [...new Set(D.claims.flatMap(spOfC))].sort((a, b) => a === "human" ? -1 : b === "human" ? 1 : a.localeCompare(b)) : [];
const stmtSp = s => { const sp = new Set(D.relations.filter(r => r.b === s.statement_id && r.r.startsWith("supports")).flatMap(r => C[r.a] ? spOfC(C[r.a]) : [])); return sp.size === 1 ? [...sp][0] : "across"; };
const spPill = s => `<span class="pill sp-${esc(s)}" style="font-size:11px">${s === "across" ? "" : (s === "mouse" || s === "rat" ? ICON.mouse(11) : ICON.human(11))}${esc(spName(s))}</span> `;
const spBadge = c => SPLIT ? (spOfC(c).length > 1 ? spPill("across") : spOfC(c).map(spPill).join("")) : "";
// synthesis ([synthesis], docs/synthesis.md): statements rated from their member claims, grouped by stratum, and a
// checked narrative; the page then opens on the summary
const SYNTH = D.synthesis || null;
const SYN_ST = SYNTH ? Object.fromEntries(SYNTH.statements.map(s => [s.statement_id, s])) : {};
const SYN_STRATA = SYNTH ? [...SYNTH.strata].sort((a, b) => a.order - b.order) : [];
const SYN_LAB = Object.fromEntries(SYN_STRATA.map(s => [s.stratum, s.label]));
// statements grouped into bands: by stratum with synthesis, else by species with the species split
const BAND = SYNTH ? {list: SYN_STRATA.map(s => s.stratum), of: s => { const t = (SYN_ST[s.statement_id] || {}).stratum; return SYN_LAB[t] ? t : "across"; }, name: id => SYN_LAB[id] || id}
  : SPLIT ? {list: [...SPECIES, "across"], of: s => stmtSp(s), name: spName} : null;
const bandPill = id => `<span class="pill ${SYNTH ? (id === "across" ? "sp-across" : /mouse|animal|model/i.test(BAND.name(id)) ? "sp-mouse" : "") : "sp-" + esc(id)}" style="font-size:11px">${esc(BAND.name(id))}</span> `;

// ------------------------------------------------------------------ chart primitives (SVG strings)
function niceMax(v) { const m = Math.max(v, 1e-6), p = Math.pow(10, Math.floor(Math.log10(m))), f = m / p; return ([1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10].find(x => f <= x + 1e-9)) * p; }
function ticks(lo, hi, n = 4) { const step = niceMax((hi - lo) / n); const out = []; for (let t = Math.ceil(lo / step) * step; t <= hi + 1e-9; t += step) out.push(+t.toFixed(10)); return out; }
// forest: rows {label, est, lo, hi, sig, tip, href, labelHref, note}
function forest(rows, o = {}) {
  const W = o.width || 620, LW = o.labelW || 210, RH = o.rowH || 24, top = 8, H = top + rows.length * RH + 34;
  const ests = rows.filter(r => r.est != null && !isNaN(r.est)).map(r => Math.abs(r.est)), cis = rows.flatMap(r => [Math.abs(r.lo ?? r.est ?? 0), Math.abs(r.hi ?? r.est ?? 0)]);
  let ext = o.max || niceMax(Math.min(Math.max(0.1, ...cis), Math.max(0.3, ...ests) * 2.2) * 1.05);
  const NW = o.noteW || 0, x = v => LW + 10 + (v + ext) / (2 * ext) * (W - LW - 24 - NW);
  let s = `<svg viewBox="0 0 ${W} ${H}" width="100%" style="max-width:${W}px">`;
  if (o.band) s += `<rect x="${x(-o.band)}" y="${top}" width="${x(o.band) - x(-o.band)}" height="${H - 30 - top}" fill="var(--accent-soft)" opacity=".8"/>`;
  for (const t of ticks(-ext, ext)) s += `<line class="gr" x1="${x(t)}" x2="${x(t)}" y1="${top}" y2="${H - 30}"/><text x="${x(t)}" y="${H - 16}" text-anchor="middle">${+t.toFixed(2)}</text>`;
  s += `<line class="zero" x1="${x(0)}" x2="${x(0)}" y1="${top}" y2="${H - 30}"/>`;
  s += `<text x="${(LW + W - NW) / 2}" y="${H - 2}" text-anchor="middle">${esc(o.axis || "effect")}</text>`;
  rows.forEach((r, i) => {
    const y = top + i * RH + RH / 2;
    s += `<rect x="0" y="${y - RH / 2}" width="${W}" height="${RH}" fill="transparent"${attr(r.tip, r.href)}/>`;
    s += `<text x="${LW}" y="${y + 4}" text-anchor="end" class="${r.labelHref || r.href ? "link" : "lab"}"${attr(null, r.labelHref || r.href)}>${esc(r.label)}</text>`;
    if (r.est == null || isNaN(r.est)) { s += `<text x="${x(0) + 6}" y="${y + 4}" class="sub">no estimate</text>`; return; }
    const col = r.color || signColor(r.est), lo = r.lo ?? r.est, hi = r.hi ?? r.est;
    s += `<line x1="${x(Math.max(-ext, lo))}" x2="${x(Math.min(ext, hi))}" y1="${y}" y2="${y}" stroke="${col}" stroke-width="2" stroke-linecap="round" pointer-events="none"/>`;
    if (lo < -ext) s += `<path d="M${x(-ext) + 5},${y - 4} L${x(-ext)},${y} L${x(-ext) + 5},${y + 4}" fill="none" stroke="${col}" stroke-width="1.5"/>`;
    if (hi > ext) s += `<path d="M${x(ext) - 5},${y - 4} L${x(ext)},${y} L${x(ext) - 5},${y + 4}" fill="none" stroke="${col}" stroke-width="1.5"/>`;
    s += `<circle cx="${x(Math.max(-ext, Math.min(ext, r.est)))}" cy="${y}" r="5.5" fill="${r.sig ? col : css("--panel")}" stroke="${col}" stroke-width="2" pointer-events="none"/>`;
    if (r.note) s += `<text x="${W - 2}" y="${y + 4}" text-anchor="end">${esc(r.note)}</text>`;
  });
  return s + "</svg>";
}
// heatmap: rows/cols {key,label,href}; get(r,c) -> {v, sig, tip, href}
function heatmap(rows, cols, get, o = {}) {
  const cw = o.cw || 40, ch = o.ch || 24, LW = o.labelW || 270, CH = o.colH || 140, GH = 26, max = o.max || 1;
  const ys = []; let acc = CH; rows.forEach((r, i) => { if (r.group && i > 0) acc += GH; else if (r.group) acc += GH - 6; ys.push(acc); acc += ch; });
  const W = LW + cols.length * cw + Math.round(CH * 0.75), H = acc + 6;
  let s = `<svg viewBox="0 0 ${W} ${H}" width="100%" style="max-width:${W}px">`;
  cols.forEach((c, j) => { const x = LW + j * cw + cw / 2; s += `<text transform="translate(${x - 2},${CH - 8}) rotate(-45)" class="${c.href ? "link" : "lab"}"${attr(c.tip, c.href)}>${esc(c.label)}</text>`; });
  rows.forEach((r, i) => {
    const y = ys[i];
    if (r.group) s += `<text x="${LW - 8}" y="${y - 8}" text-anchor="end" style="font-weight:700;fill:var(--muted);font-size:10.5px;letter-spacing:.07em">${esc(r.group.toUpperCase())}</text><line x1="${LW}" x2="${LW + cols.length * cw}" y1="${y - 4}" y2="${y - 4}" class="ax"/>`;
    s += `<text x="${LW - 8}" y="${y + ch / 2 + 4}" text-anchor="end" class="${r.href ? "link" : "lab"}"${attr(null, r.href)}>${esc(r.label)}</text>`;
    cols.forEach((c, j) => {
      const v = get(r, c), x = LW + j * cw;
      if (!v || v.v == null || isNaN(v.v)) { s += `<rect x="${x + 1}" y="${y + 1}" width="${cw - 2}" height="${ch - 2}" rx="3" fill="var(--bg)" stroke="var(--grid)"/>`; return; }
      s += `<rect x="${x + 1}" y="${y + 1}" width="${cw - 2}" height="${ch - 2}" rx="3" fill="${divColor(v.v, max)}"${attr(v.tip, v.href)}/>`;
      if (v.sig) s += `<circle cx="${x + cw / 2}" cy="${y + ch / 2}" r="3" fill="${Math.abs(v.v) > max * .55 ? "#fff" : css("--ink")}" pointer-events="none"/>`;
    });
  });
  return s + "</svg>";
}
// diverging horizontal bars: items {label, v, sig, tip, href}
// why claims are untested (oktopy.untested): one category per untested claim; the counts add up to the untested total
const UNT_COL = {data: "#8f949c", modality: "#2b5c9e", publication: "#c2571a", resource: "#7a5ba8", engine: "#1f7a4d", curation: "#c7881a", by_design: "#5c6670", unclear: "#b4302f"};
function untestedPanel() {
  const n = D.untested_counts || [];
  if (!n.length) return "";
  const cats = n.filter(r => !r.code && r.category !== "all" && r.n > 0), all = n.find(r => r.category === "all");
  const codes = cat => n.filter(r => r.category === cat && r.code && r.n > 0);
  return `<h3>Why ${all ? all.n : ""} claims are untested</h3><p class="mtxt">Each untested claim has one reason, so the counts add up. The reason comes from the engine's own notes on every dataset it tried, or from a curated row where only a person can judge.</p>
    ${hbars(cats.map(r => ({label: r.label, v: r.n, color: UNT_COL[r.category] || "#5c6670"})), {width: 560, labelW: 260, positive: true, axis: "untested claims"})}
    <table><thead><tr><th>Reason</th><th class="num">Claims</th></tr></thead><tbody>${cats.map(r => `<tr><td colspan="2"><b style="color:${UNT_COL[r.category] || "inherit"}">${esc(r.label)}</b> (${r.n})</td></tr>` + codes(r.category).map(x => `<tr><td class="sub">${esc(x.label)}</td><td class="num">${x.n}</td></tr>`).join("")).join("")}</tbody></table>`;
}
function hbars(items, o = {}) {
  const W = o.width || 560, LW = o.labelW || 230, RH = o.rowH || 22, H = items.length * RH + 36;
  const ext = o.max || niceMax(Math.max(0.1, ...items.map(i => Math.abs(i.v || 0))) * 1.05);
  const allPos = o.positive || items.every(i => (i.v || 0) >= 0);
  const x0 = allPos ? LW + 8 : LW + 8 + (W - LW - 16) / 2, sc = allPos ? (W - LW - 16) / ext : (W - LW - 16) / 2 / ext;
  let s = `<svg viewBox="0 0 ${W} ${H}" width="100%" style="max-width:${W}px">`;
  for (const t of ticks(allPos ? 0 : -ext, ext)) s += `<line class="gr" x1="${x0 + t * sc}" x2="${x0 + t * sc}" y1="0" y2="${H - 26}"/><text x="${x0 + t * sc}" y="${H - 12}" text-anchor="middle">${+t.toFixed(2)}</text>`;
  items.forEach((it, i) => {
    const y = i * RH, v = it.v || 0, w = Math.abs(v) * sc, x = v < 0 ? x0 - w : x0, col = it.color || signColor(v);
    s += `<rect x="0" y="${y}" width="${W}" height="${RH}" fill="transparent"${attr(it.tip, it.href)}/>`;
    s += `<text x="${LW}" y="${y + RH / 2 + 4}" text-anchor="end" class="${it.href ? "link" : "lab"}"${attr(null, it.href)}>${esc(it.label)}</text>`;
    s += `<rect x="${x}" y="${y + 4}" width="${Math.max(w, 1)}" height="${RH - 8}" rx="3" fill="${col}" opacity="${it.sig === false ? .38 : 1}" pointer-events="none"/>`;
  });
  s += `<line class="zero" x1="${x0}" x2="${x0}" y1="0" y2="${H - 26}"/>`;
  if (o.axis) s += `<text x="${(LW + W) / 2}" y="${H - 1}" text-anchor="middle">${esc(o.axis)}</text>`;
  return s + "</svg>";
}
// stacked horizontal 100% bars: rows {label, href, segs:[{k,n,color,label}]}
function stacked(rows, o = {}) {
  const W = o.width || 760, LW = o.labelW || 250, RH = 26, H = rows.length * RH + 6;
  let s = `<svg viewBox="0 0 ${W} ${H}" width="100%" style="max-width:${W}px">`;
  rows.forEach((r, i) => {
    const y = i * RH, tot = r.segs.reduce((a, b) => a + b.n, 0) || 1; let x = LW + 8;
    s += `<text x="${LW}" y="${y + 17}" text-anchor="end" class="${r.href ? "link" : "lab"}"${attr(null, r.href)}>${esc(r.label)}</text>`;
    for (const g of r.segs) { const w = (W - LW - 60) * g.n / tot; if (w > 0) s += `<rect x="${x}" y="${y + 5}" width="${Math.max(w - 2, .5)}" height="${RH - 10}" rx="3" fill="${g.color}"${attr(tip(r.label, [`${esc(g.label)}: <b>${g.n}</b> claims (${pct(g.n, tot)}%)`]), r.href)}/>`; x += w; }
    s += `<text x="${W - 4}" y="${y + 17}" text-anchor="end">${tot}</text>`;
  });
  return s + "</svg>";
}
// small multiple: ordered categories with CI
function stageChart(pts, o = {}) {
  const W = o.width || 250, H = o.height || 160, L = 36, B = 30, T = 22;
  const ests = pts.filter(p => p.est != null).map(p => Math.abs(p.est));
  const ext = o.max || niceMax(Math.max(0.3, ...ests) * 1.6);
  const x = i => L + 12 + i * (W - L - 24) / Math.max(1, pts.length - 1), y = v => T + (ext - v) / (2 * ext) * (H - T - B);
  let s = `<svg viewBox="0 0 ${W} ${H}" width="100%" style="max-width:${W}px">`;
  if (o.title) s += `<text x="0" y="13" class="${o.href ? "link" : "lab"}" style="font-weight:600"${attr(null, o.href)}>${esc(o.title)}</text>`;
  for (const t of ticks(-ext, ext, 3)) s += `<line class="gr" x1="${L}" x2="${W}" y1="${y(t)}" y2="${y(t)}"/><text x="${L - 4}" y="${y(t) + 4}" text-anchor="end">${+t.toFixed(2)}</text>`;
  s += `<line class="zero" x1="${L}" x2="${W}" y1="${y(0)}" y2="${y(0)}"/>`;
  const ok = pts.map((p, i) => [p, i]).filter(([p]) => p.est != null);
  if (ok.length > 1) s += `<polyline fill="none" stroke="var(--muted)" stroke-width="1.5" points="${ok.map(([p, i]) => `${x(i)},${y(p.est)}`).join(" ")}"/>`;
  pts.forEach((p, i) => {
    s += `<text x="${x(i)}" y="${H - 10}" text-anchor="middle">${esc(p.label)}</text>`;
    if (p.est == null) return;
    const col = signColor(p.est), lo = p.est - 1.96 * (p.se || 0), hi = p.est + 1.96 * (p.se || 0);
    s += `<line x1="${x(i)}" x2="${x(i)}" y1="${y(Math.max(-ext, lo))}" y2="${y(Math.min(ext, hi))}" stroke="${col}" stroke-width="2"/>`;
    if (hi > ext) s += `<path d="M${x(i) - 4},${y(ext) + 5} L${x(i)},${y(ext)} L${x(i) + 4},${y(ext) + 5}" fill="none" stroke="${col}" stroke-width="1.5"/>`;
    if (lo < -ext) s += `<path d="M${x(i) - 4},${y(-ext) - 5} L${x(i)},${y(-ext)} L${x(i) + 4},${y(-ext) - 5}" fill="none" stroke="${col}" stroke-width="1.5"/>`;
    s += `<circle cx="${x(i)}" cy="${y(p.est)}" r="5.5" fill="${p.sig ? col : css("--panel")}" stroke="${col}" stroke-width="2"${attr(p.tip)}/>`;
  });
  return s + "</svg>";
}
// brain map drawn from the ggseg atlas outlines (Desikan-Killiany cortex, FreeSurfer subcortical segmentation)
const ANATV = Object.fromEntries(D.anat.map(v => [v.key, v]));
function brainView(V, vals, o) {
  const fs = V.fs, max = o.max || 1, uid = "b" + Math.random().toString(36).slice(2, 8), NS = `vector-effect="non-scaling-stroke"`;
  let defs = "", s = "";
  for (const d of V.base) s += `<path d="${d}" fill="var(--brain)" stroke="var(--muted)" stroke-width="1.1" ${NS}/>`;
  V.parcels.forEach((p, i) => {
    if (!p.site) {
      const n = p.name || "", fill = /Ventricle/.test(n) ? "var(--panel)" : /^CC_/.test(n) ? "var(--brain2)" : "var(--brain)";
      s += `<path d="${p.d}" fill="${fill}" stroke="var(--muted)" stroke-width=".6" stroke-opacity=".7" ${NS}><title>${esc(n.replace(/_left$/, "").replace(/-/g, " "))}</title></path>`; return; }
    const v = vals[p.site], sel = o.selected === p.site, href = "#region/" + enc(p.site);
    let clip = "";
    if (p.clip) { const [x0, y0, x1, y1] = p.clip; defs += `<clipPath id="${uid}${i}"><rect x="${x0}" y="${y0}" width="${x1 - x0}" height="${y1 - y0}"/></clipPath>`; clip = ` clip-path="url(#${uid}${i})"`; }
    s += `<path d="${p.d}"${clip} fill="${v ? divColor(v.v, max) : "var(--brain2)"}" stroke="${sel ? css("--accent") : v && v.p < 0.05 ? css("--ink") : css("--muted")}" stroke-width="${sel ? 3 : v && v.p < 0.05 ? 1.8 : .8}" ${NS}${v ? "" : ` stroke-dasharray="3 2"`}${attr(v ? v.tip : tip(p.site, ["no estimate for this selection"]), href)}/>`;
  });
  for (const L of V.labels) {
    const v = vals[L.site], st = D.sites[L.site] || {}, gap = L.anchor === "end" ? fs * .3 : -fs * .3;
    s += `<polyline points="${L.ax},${L.ay} ${L.lx + gap * 2},${L.ly - fs * .35} ${L.lx + gap},${L.ly - fs * .35}" fill="none" stroke="var(--muted)" stroke-width=".8" ${NS} pointer-events="none"/><circle cx="${L.ax}" cy="${L.ay}" r="${fs * .14}" fill="var(--ink)" pointer-events="none"/>`;
    s += `<text x="${L.lx}" y="${L.ly}" text-anchor="${L.anchor}" style="font-size:${fs}px;${v ? "fill:var(--ink)" : "fill:var(--muted)"}"${attr(v ? v.tip : null, "#region/" + enc(L.site))}>${esc(L.text)}${st.stage ? ` · ${esc(F.site_stage_short || "S")}${st.stage}` : ""}<tspan x="${L.lx}" dy="${fs * 1.15}" style="font-weight:700">${v ? (v.v > 0 ? "+" : "") + f2(v.v) : "not sampled"}</tspan></text>`;
  }
  return `<svg viewBox="${V.vb.join(" ")}" width="100%" role="img" aria-label="${esc(V.title)}"><defs>${defs}</defs>${s}</svg>`;
}
function brain(vals, o = {}) {
  const views = o.views || ["lateral", "medial", "coronal", "sagittal"];
  return `<div class="brainviews"${views.length === 1 ? ' style="grid-template-columns:1fr!important"' : ""}>${views.map(k => `<figure><figcaption>${esc(ANATV[k].title)}</figcaption>${brainView(ANATV[k], vals, o)}</figure>`).join("")}${o.extra ? `<div>${o.extra}</div>` : ""}</div>`;
}
const divLegend = (lo, hi, label) => `<span class="legend"><span>${esc(lo)}</span><span class="gradient" style="background:linear-gradient(90deg,${css("--neg")},${css("--mid")},${css("--pos")})"></span><span>${esc(hi)}</span><span class="sub">${esc(label || "")}</span></span>`;
const outLegend = (keys = OUTK) => `<div class="legend">${keys.map(k => `<span><i style="background:${OUT[k][1]}"></i>${OUT[k][0]}</span>`).join("")}</div>`;
const sigLegend = `<span class="legend"><span><svg width="14" height="14" style="vertical-align:-2px"><circle cx="7" cy="7" r="5" fill="var(--muted)"/></svg> filled / dot = FDR &lt; 0.05</span><span><svg width="14" height="14" style="vertical-align:-2px"><circle cx="7" cy="7" r="5" fill="none" stroke="var(--muted)" stroke-width="2"/></svg> open = not significant</span></span>`;
const badge = o => `<span class="badge"><i style="background:${(OUT[o] || OUT.not_testable)[1]}"></i>${(OUT[o] || ["–"])[0]}</span>`;
function strip(id) { // one square per dataset, coloured by outcome
  const ev = Object.fromEntries((EV_C[id] || []).map(e => [e.d, e]));
  return `<span style="display:inline-flex;gap:2px;vertical-align:middle">` + DSORDER.map(d => { const e = ev[d]; const o = e ? e.o : null;
    return `<i style="display:inline-block;width:8px;height:12px;border-radius:2px;background:${o ? OUT[o]?.[1] || css("--untested") : "transparent"};border:1px solid ${e && e.role === "source" ? css("--ink") : "transparent"}"${attr(tip(d, [e ? (OUT[e.o]?.[0] || e.o) + (e.role === "source" ? " (source data)" : "") : "not tested"]))}></i>`; }).join("") + `</span>`;
}

// ------------------------------------------------------------------ experiments (oktopy.experiments): the authors'
// orthogonal experiments that checked a claim. Shown with the claim, never rated.
const EXPS = D.experiments || [];
const EXP_ID = {}, EXP_C = {}, EXP_FORMER = {};
for (const x of EXPS) { EXP_ID[x.id] = x; for (const c of x.claims || []) (EXP_C[c] ??= []).push(x); if (x.former_claim_id) EXP_FORMER[x.former_claim_id] = x; }
const EXP_ASSAYS = [...new Set(EXPS.map(x => x.assay).filter(Boolean))].sort();
const EXP_RES = {confirms: ["Confirms the claim", "var(--good)"], direction_only: ["Same direction, significance not shown", "var(--warn)"],
  not_significant: ["No significant difference", "var(--none)"], contradicts: ["Contradicts the claim", "var(--crit)"], no_contrast: ["No group comparison", "var(--accent)"]};
const EXP_TISSUE = {same_donors: "the sequenced donors", same_cohort: "the same cohort, other donors", independent_cohort: "an independent cohort", unknown: "not stated"};
const expMark = c => EXP_C[c.id] ? `<span class="xmark" title="${esc(EXP_C[c.id].map(x => x.assay).filter((v, i, a) => a.indexOf(v) === i).join(", "))}: checked by the authors with an experiment">◆</span> ` : "";
const expBadge = x => `<span class="badge"><i style="background:${(EXP_RES[x.result] || ["", "var(--none)"])[1]}"></i>${esc((EXP_RES[x.result] || [x.result])[0])}</span>`;
const expNum = v => { const n = parseInt(v, 10); return isNaN(n) ? null : n; };
function expDonors(x) {
  const a = x.n_case ?? "", b = x.n_ref ?? "";
  if (a === "" && b === "") return "not reported";
  return x.comparison === "none" || b === "" ? `${esc(a)} donor${expNum(a) === 1 ? "" : "s"}` : `${esc(a)} vs ${esc(b)} donors`;
}
function expFlags(x) {
  const f = [], n = [x.n_case, x.n_ref].map(expNum).filter(v => v != null);
  if (x.unit_of_analysis === "unclear") f.push("The paper does not say what the test treated as independent: donors, or cells.");
  else if (x.unit_of_analysis && x.unit_of_analysis !== "donors" && x.result !== "no_contrast") f.push(`The test treated ${esc(x.unit_of_analysis)} as independent, not donors.`);
  if (n.length && Math.min(...n) <= 4) f.push(`Only ${Math.min(...n)} donor${Math.min(...n) === 1 ? "" : "s"}${n.length > 1 ? " in the smaller group" : ""}.`);
  return f;
}
const geneChips = l => split(String(l || "").replace(/,/g, ";")).map(g => `<a class="chip" href="#gene/${enc(g)}"><i>${esc(g)}</i></a>`).join("");
function expCard(x, focus) {
  const fl = expFlags(x);
  return `<div class="xcard${focus ? " on" : ""}" id="exp-${esc(x.id)}"><div class="xhead"><b>${esc(x.assay)}</b> · ${esc(x.readout)}<span class="sub"> · ${esc(x.id)}${x.former_claim_id ? ` (was claim ${esc(x.former_claim_id)})` : ""}</span>${expBadge(x)}</div>
  <div class="xdon">${expDonors(x)}${x.n_units ? `<span class="sub"> · ${esc(x.n_units)}</span>` : ""}</div>
  ${fl.length ? `<div class="xflag">${fl.join(" ")}</div>` : ""}
  <p>${esc(x.statement)}</p>
  <dl class="kv"><dt>Measured</dt><dd>${geneChips(x.targets)}${x.counterstain ? ` <span class="sub">gated on</span> ${geneChips(x.counterstain)}` : ""}</dd>
  <dt>Comparison</dt><dd>${x.comparison === "none" ? "none" : `${esc(x.comparison)} · ${esc(x.direction)}`}</dd>
  <dt>Unit of analysis</dt><dd>${esc(x.unit_of_analysis)}</dd><dt>Tissue</dt><dd>${esc(EXP_TISSUE[x.tissue_source] || x.tissue_source)}</dd>
  ${x.reported_stat ? `<dt>Reported</dt><dd>${esc(x.reported_stat)}</dd>` : ""}
  <dt>Figure</dt><dd>${x.figure_url ? `<a href="${esc(/^10\./.test(x.figure_url) ? "https://doi.org/" + x.figure_url : x.figure_url)}" target="_blank" rel="noopener">${esc(x.figure)} →</a>` : esc(x.figure)}</dd>
  ${x.marker_check ? `<dt>Marker check</dt><dd>${esc(x.marker_check)}</dd>` : ""}</dl>
  ${x.quote ? `<blockquote>“${esc(x.quote)}”</blockquote>` : ""}${x.notes ? `<div class="note">Note: ${esc(x.notes)}</div>` : ""}</div>`;
}
function expSection(id, focus) {
  const l = EXP_C[id]; if (!l) return "";
  return `<section class="card" id="experiments"><h2>Experimental validation</h2><p class="sub">Experiments the authors ran with another method to check this claim (${l.length}). Shown as reported; they do not change the rating.</p>${l.map(x => expCard(x, x.id === focus)).join("")}</section>`;
}
function expGeneSection(g) {
  const G = String(g).toUpperCase(), has = v => split(String(v || "").replace(/,/g, ";")).some(t => t.toUpperCase() === G);
  const l = EXPS.filter(x => has(x.targets) || has(x.counterstain)); if (!l.length) return "";
  return `<section class="card" id="experiments"><h2>Experimental validations (${l.length})</h2><p class="sub">Experiments in which the authors measured <i>${esc(g)}</i> to check a claim; shown, not rated.</p>
  <table><thead><tr><th>Experiment</th><th>Result</th><th>Donors</th><th>Checks the claim</th></tr></thead><tbody>${l.map(x => `<tr data-href="#claim/${enc(x.claims[0])}/${enc(x.id)}"><td><b>${esc(x.assay)}</b> · ${esc(x.readout)}<div class="sub">${esc(x.figure)}${has(x.targets) ? "" : " · used as a marker"}</div></td><td>${expBadge(x)}</td><td>${expDonors(x)}</td><td>${(x.claims || []).map(c => `<a href="#claim/${enc(c)}/${enc(x.id)}">${esc(c)}</a> ${esc(C[c]?.statement || "")}`).join("<br>")}</td></tr>`).join("")}</tbody></table></section>`;
}

// ------------------------------------------------------------------ data helpers
const progRow = (p, c, t) => D.prog.find(r => r.programme === p && r.cell_class === c && r.test === t);
const PROG_LIST = Object.keys(PROG).filter(p => D.prog.some(r => r.programme === p));
const groupsOf = list => { const g = {}; list.forEach(p => (g[PROG[p]?.group || "Other"] ??= []).push(p)); return g; };
const GROUP_ORDER = F.programme_groups || [...new Set(Object.values(PROG).map(p => p.group))];
const orderedProgs = () => GROUP_ORDER.flatMap(g => PROG_LIST.filter(p => PROG[p].group === g));
const progCells = () => CELLS.filter(c => D.prog.some(r => r.cell_class === c && r.test === MAIN));
const progTip = r => tip(`${pname(r.programme)} · ${cname(r.cell_class)}`, [esc(TESTS[r.test] || r.test), `effect <b>${f2(r.est)}</b> (95% CI ${f2(r.est - 1.96 * r.se)} to ${f2(r.est + 1.96 * r.se)})`, `FDR ${fp(r.fdr)} · ${r.k} datasets`]);
const SITE_OF_REGION = {}; for (const [s, p] of Object.entries(D.sites)) for (const r of p.regions) SITE_OF_REGION[r] = s;
function claimsAbout(fn) { return D.claims.filter(fn).sort((a, b) => ratingScore(a) - ratingScore(b) || (a.rank ?? 1e9) - (b.rank ?? 1e9)); }
function claimTable(list, o = {}) {
  if (!list.length) return `<div class="empty">No claims.</div>`;
  const n = o.limit || 400;
  return `${outLegend()}<table><thead><tr><th>Claim</th><th>Statement</th><th>Rating</th><th>Tested in each dataset</th></tr></thead><tbody>${list.slice(0, n).map(c =>
    `<tr data-href="#claim/${enc(c.id)}"><td class="sub" style="white-space:nowrap">${esc(c.id)}</td><td>${originBadge(c)}${expMark(c)}${esc(c.statement)}</td><td style="white-space:nowrap">${ratingBadge(c)}</td><td>${strip(c.id)}</td></tr>`).join("")}</tbody></table>${list.length > n ? `<div class="note">${list.length - n} more not shown.</div>` : ""}`;
}

// ------------------------------------------------------------------ pages
const pages = {};
