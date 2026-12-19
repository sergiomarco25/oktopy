// --- genes
pages.genes = () => {
  if (!GCONS.length) return genesPagePlain();
  const CLONE = /^[A-Z]{1,2}\d{5,6}\.\d+$/;
  const G = D.genes.filter(g => g.con === geneState.con && !CLONE.test(g.gene));
  const by = {}; for (const g of G) (by[g.gene] ??= {})[g.cell_class] = g;
  const classes = CELLS.filter(c => G.some(g => g.cell_class === c && g.fdr < 0.05));
  const best = gn => Object.values(by[gn]).reduce((a, b) => (b.fdr < a.fdr ? b : a));
  const nSig = gn => Object.values(by[gn]).filter(x => x.fdr < 0.05 && Math.sign(x.est) === Math.sign(best(gn).est)).length;
  const score = gn => nSig(gn) * 2 + (by[gn].ALL?.fdr < 0.05 ? 3 : 0) + Math.min(10, -Math.log10(Math.max(1e-300, best(gn).fdr))) / 10;
  const ranked = Object.keys(by).filter(gn => best(gn).fdr < 0.05).sort((a, b) => score(b) - score(a));
  const up = ranked.filter(gn => best(gn).est > 0).slice(0, 24), dn = ranked.filter(gn => best(gn).est < 0).slice(0, 24);
  const lab = (GCONS.find(c => c.code === geneState.con) || {}).label || geneState.con;
  const sel = GCONS.length > 1 ? `<div class="controls">Comparison <select onchange="geneState.con=this.value;rerender()">${GCONS.map(c => `<option value="${esc(c.code)}" ${c.code === geneState.con ? "selected" : ""}>${esc(c.label)}</option>`).join("")}</select></div>` : "";
  return `<div class="pgwide"><div class="kicker">Genes</div><h1>Which genes change, in which cells</h1>
  <p class="lead">Every dataset's donor-level differential expression, pooled per gene and cell type. Shown here: the genes that change most consistently across datasets and cell types, then the genes the published claims name and how those claims fared. Click a gene for its page.</p></div>
  <div class="sechead" style="margin-top:14px"><div></div>${sel}</div>
  <section class="fig"><div class="fighead"><span class="fignum">Figure 1</span><h2>The most consistent changes, ${esc(lab)}</h2><p>Rows: genes ranked by the number of cell types in which they change in the same direction (FDR &lt; 0.05) across datasets. Colour: pooled log2 fold change, red up, blue down; a dot marks FDR &lt; 0.05. Hover a cell for the numbers.</p></div>
    <div class="two"><div><h3>Up</h3>${geneHeat(up, classes, by)}</div><div><h3>Down</h3>${geneHeat(dn, classes, by)}</div></div>
    <div class="legend"><span><i style="background:${divColor(-2, 2)}"></i>log2FC −2</span><span><i style="background:${divColor(0, 2)}"></i>0</span><span><i style="background:${divColor(2, 2)}"></i>+2</span><span>· FDR &lt; 0.05</span><span>blank: not tested in ≥ 2 datasets or not among the kept genes</span></div></section>
  ${gnsSection(2)}`;
};
function geneHeat(genes, classes, by) {
  if (!genes.length) return `<div class="empty">None.</div>`;
  const cw = 17, rh = 17, lw = 92, th = 120, W = lw + classes.length * cw + 4, H = th + genes.length * rh + 4;
  let s = `<svg class="gheat" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img" aria-label="Genes by cell type">`;
  classes.forEach((c, j) => { const x = lw + j * cw + cw / 2;
    s += `<g transform="translate(${x - 7} ${th - 16})">${glyph(c, 14)}</g><text x="${x}" y="${th - 20}" transform="rotate(-60 ${x} ${th - 20})" font-size="10.5" fill="var(--ink2)">${esc(cname(c))}</text>`; });
  genes.forEach((gn, i) => { const y = th + i * rh;
    s += `<a href="#gene/${enc(gn)}"><text x="${lw - 6}" y="${y + rh / 2 + 4}" text-anchor="end" font-size="11.5" font-style="italic" fill="var(--ink)">${esc(gn)}</text></a>`;
    classes.forEach((c, j) => { const r = by[gn][c], x = lw + j * cw;
      if (!r) { s += `<rect x="${x + .5}" y="${y + .5}" width="${cw - 1}" height="${rh - 1}" fill="#fafaf8"/>`; return; }
      s += `<rect x="${x + .5}" y="${y + .5}" width="${cw - 1}" height="${rh - 1}" fill="${divColor(r.est, 2)}" data-tip="<b>${esc(gn)}</b> in ${esc(cname(c))}<br>log2FC ${f2(r.est)} · FDR ${fp(r.fdr)}<br>${r.k} datasets, ${pct(r.frac_dir, 1)}% same direction"/>${r.fdr < 0.05 ? `<circle cx="${x + cw / 2}" cy="${y + rh / 2}" r="1.9" fill="#16181d" opacity=".75" pointer-events="none"/>` : ""}`; }); });
  return `<div class="dpwrap">${s}</svg></div>`;
}
// the genes the published claims name, as a figure: rows are the most named genes (case variants of one symbol merged;
// the species filter keeps human and mouse apart), a stacked bar of how their claims fared and a gene x cell-type dot matrix
const gnsState = {cell: "", sp: ""};
const GNS_SUP = v => /^Supported|^Likely supported/.test(v || "");
function gnsAgg() {  // upper-case symbol -> {forms: {symbol: n}, named: Set, sig: Set}
  const a = {};
  for (const [g, [named, sig]] of Object.entries(D.gene_claims || {})) {
    const k = g.toUpperCase(), r = a[k] ??= {forms: {}, named: new Set(), sig: new Set()};
    r.forms[g] = (r.forms[g] || 0) + named.length + sig.length / 1000;
    named.forEach(id => r.named.add(id)); sig.forEach(id => r.sig.add(id));
  }
  for (const r of Object.values(a)) r.label = Object.entries(r.forms).sort((x, y) => y[1] - x[1])[0][0];
  return a;
}
const gnsClaimsOf = g => { const r = gnsAgg()[String(g).toUpperCase()]; return r ? [[...r.named], [...r.sig].filter(id => !r.named.has(id))] : [[], []]; };
const gnsHex = (t) => { const a = [0xe4, 0xe4, 0xe0], b = [0x1f, 0x7a, 0x4d]; return "#" + a.map((x, i) => Math.round(x + (b[i] - x) * t).toString(16).padStart(2, "0")).join(""); };
const gnsCellOrder = cs => cs.sort((a, b) => (a === "All") - (b === "All") || (CELLS.indexOf(a) + 1 || 999) - (CELLS.indexOf(b) + 1 || 999) || a.localeCompare(b));
function gnsFigure(n = 40) {
  const agg = gnsAgg();
  const keep = c => c && !isF(c) && (!gnsState.cell || split(c.cell_types).includes(gnsState.cell)) && (!gnsState.sp || spOfC(c).includes(gnsState.sp));
  const rows = Object.values(agg).map(r => ({...r, cl: [...r.named].map(id => C[id]).filter(keep)})).filter(r => r.cl.length)
    .sort((a, b) => b.cl.length - a.cl.length || b.cl.filter(c => GNS_SUP(c.verdict)).length - a.cl.filter(c => GNS_SUP(c.verdict)).length || a.label.localeCompare(b.label));
  const all = Object.values(agg).filter(r => [...r.named].some(id => C[id] && !isF(C[id])));
  const cellsAll = gnsCellOrder([...new Set(all.flatMap(r => [...r.named].flatMap(id => C[id] && !isF(C[id]) ? split(C[id].cell_types) : [])))]);
  const ctl = `<div class="gnsctl"><label>Cell type <select onchange="gnsState.cell=this.value;rerender()"><option value="">all cell types</option>${cellsAll.map(c => `<option value="${esc(c)}" ${c === gnsState.cell ? "selected" : ""}>${esc(c === "All" ? "claims about all cells" : cname(c))}</option>`).join("")}</select></label>
    ${SPLIT ? `<label>Species <select onchange="gnsState.sp=this.value;rerender()"><option value="">all species</option>${SPECIES.map(sp => `<option value="${esc(sp)}" ${sp === gnsState.sp ? "selected" : ""}>${esc(spName(sp))}</option>`).join("")}</select></label>` : ""}
    <span class="sub">${rows.length} genes named${gnsState.cell || gnsState.sp ? " with these filters" : ""}; the top ${Math.min(n, rows.length)} shown</span></div>`;
  if (!rows.length) return ctl + `<div class="empty">No claim names a gene with these filters.</div>`;
  const top = rows.slice(0, n);
  const cols = gnsCellOrder([...new Set(top.flatMap(r => r.cl.flatMap(c => split(c.cell_types))))]);
  const rh = 18, lw = 92, bw = 300, gap = 46, cw = 19, th = 118, mx = Math.max(...top.map(r => r.cl.length));
  const x0 = lw, m0 = lw + bw + gap, W = m0 + cols.length * cw + 10, H = th + top.length * rh + 6, sc = bw / mx;
  const ticks = [...new Set([0, Math.round(mx / 4), Math.round(mx / 2), Math.round(3 * mx / 4), mx])].filter(t => t >= 0);
  const vs = VORDER.filter(v => top.some(r => r.cl.some(c => (c.verdict || "Untested") === v)));
  let s = `<svg class="gnsfig" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img" aria-label="Genes named by the claims">`;
  s += `<text x="${x0}" y="${th - 34}" font-size="11" fill="var(--muted)">claims naming the gene, by rating</text>`;
  ticks.forEach(t => { const x = x0 + t * sc; s += `<line x1="${x}" x2="${x}" y1="${th - 8}" y2="${H - 4}" stroke="var(--grid)"/><text x="${x}" y="${th - 14}" font-size="10.5" fill="var(--muted)" text-anchor="middle">${t}</text>`; });
  s += `<text x="${m0}" y="${th - 100}" font-size="11" fill="var(--muted)">claims per cell type</text>`;
  cols.forEach((c, j) => { const x = m0 + j * cw + cw / 2;
    s += `<text x="${x + 3}" y="${th - 8}" transform="rotate(-55 ${x + 3} ${th - 8})" font-size="10.5" fill="var(--ink2)">${esc(c === "All" ? "all cells" : cname(c))}</text>`; });
  top.forEach((r, i) => { const y = th + i * rh, cnt = {}; r.cl.forEach(c => { const v = c.verdict || "Untested"; cnt[v] = (cnt[v] || 0) + 1; });
    const forms = Object.keys(r.forms).filter(f => f !== r.label);
    const tipT = tip(r.label, [`${r.cl.length} claim${r.cl.length > 1 ? "s" : ""} name it${forms.length ? ` (also written ${esc(forms.join(", "))})` : ""}`, ...vs.filter(v => cnt[v]).map(v => `<i style='display:inline-block;width:8px;height:8px;background:${VCOL(v)}'></i> ${esc(v)}: ${cnt[v]}`), "Click for the gene"]);
    s += `<a href="#gene/${enc(r.label)}"><text x="${lw - 7}" y="${y + rh / 2 + 4}" text-anchor="end" font-size="11.5" font-style="italic" fill="var(--ink)">${esc(r.label)}</text></a>`;
    let x = x0; s += `<g class="gbar"${attr(tipT, "#gene/" + enc(r.label))}><rect x="${x0}" y="${y + 2}" width="${bw}" height="${rh - 4}" fill="transparent"/>`;
    vs.forEach(v => { if (!cnt[v]) return; const w = cnt[v] * sc; s += `<rect class="seg" x="${x.toFixed(1)}" y="${y + 3}" width="${Math.max(0.5, w - 0.6).toFixed(1)}" height="${rh - 6}" fill="${VCOL(v)}"/>`; x += w; });
    s += `<text x="${x + 5}" y="${y + rh / 2 + 4}" font-size="10.5" fill="var(--ink2)">${r.cl.length}</text></g>`;
    s += `<line x1="${m0 - 4}" x2="${m0 + cols.length * cw}" y1="${y + rh / 2}" y2="${y + rh / 2}" stroke="var(--grid)"/>`;
    cols.forEach((c, j) => { const l = r.cl.filter(x => split(x.cell_types).includes(c)); if (!l.length) return;
      const tested = l.filter(x => (x.verdict || "Untested") !== "Untested"), sup = tested.filter(x => GNS_SUP(x.verdict)).length;
      const rad = Math.min(cw / 2 - 1, 2.2 + 2.6 * Math.sqrt(l.length - 1)), cx = m0 + j * cw + cw / 2;
      s += `<circle cx="${cx}" cy="${y + rh / 2}" r="${rad.toFixed(1)}" ${tested.length ? `fill="${gnsHex(sup / tested.length)}" stroke="#fff" stroke-width=".6"` : `fill="#fff" stroke="var(--none)" stroke-width="1"`}${attr(tip(`${r.label} in ${c === "All" ? "all cells" : cname(c)}`, [`${l.length} claim${l.length > 1 ? "s" : ""}`, tested.length ? `${sup} of ${tested.length} tested supported` : "none tested yet"]), "#gene/" + enc(r.label))}/>`; }); });
  s += `</svg>`;
  return ctl + `<div class="dpwrap">${s}</div>
  <div class="gnsdl">${vs.map(v => `<span><i style="background:${VCOL(v)}"></i>${esc(v)}</span>`).join("")}</div>
  <div class="gnsdl"><span>Dots: size = claims (1, 4, 9)</span>${[1, 4, 9].map(k => `<span><svg width="20" height="20"><circle cx="10" cy="10" r="${Math.min(cw / 2 - 1, 2.2 + 2.6 * Math.sqrt(k - 1)).toFixed(1)}" fill="var(--none)"/></svg>${k}</span>`).join("")}
    <span>colour = share of the tested claims supported:</span>${[0, .5, 1].map(t => `<span><i class="dot" style="background:${gnsHex(t)}"></i>${t * 100}%</span>`).join("")}<span><i class="dot" style="border:1px solid var(--none)"></i>none tested</span></div>`;
}
function gnsTable() {
  const agg = Object.values(gnsAgg()), rows = agg.map(r => ({...r, cl: [...r.named].map(id => C[id]).filter(c => c && !isF(c))})).filter(r => r.cl.length)
    .sort((a, b) => b.cl.length - a.cl.length || b.sig.size - a.sig.size || a.label.localeCompare(b.label));
  const sigOnly = agg.length - rows.length;
  return `<details class="gnsall"><summary>All ${rows.length} genes the claims name, as a table</summary>${sigOnly > 0 ? `<p class="sub">${sigOnly.toLocaleString()} more genes appear only in the gene signatures the claims are tested on; find them with the search box at the top.</p>` : ""}
  <input placeholder="Filter genes…" oninput="const q=this.value.trim().toUpperCase();this.nextElementSibling.querySelectorAll('tbody tr').forEach(t=>t.style.display=!q||t.dataset.g.includes(q)?'':'none')">
  <table><thead><tr><th>Gene</th><th class="num">Claims naming it</th><th class="num">In signatures</th><th>How the claims fared</th><th>Cell types</th>${SPLIT ? "<th>Species</th>" : ""}</tr></thead><tbody>${rows.map(r => { const ct = {}; r.cl.forEach(c => split(c.cell_types).forEach(t => ct[t] = (ct[t] || 0) + 1));
    return `<tr data-href="#gene/${enc(r.label)}" data-g="${esc(Object.keys(r.forms).join(" ").toUpperCase())}"><td class="g">${esc(r.label)}</td><td class="num">${r.cl.length || ""}</td><td class="num">${r.sig.size || ""}</td><td>${r.cl.length ? vbarMini(r.cl, 120) : ""}</td>
    <td class="sub">${Object.entries(ct).sort((a, b) => b[1] - a[1]).slice(0, 3).map(([t]) => esc(t)).join(", ")}</td>${SPLIT ? `<td class="sub">${esc([...new Set(r.cl.flatMap(spOfC))].map(spName).join(", "))}</td>` : ""}</tr>`; }).join("")}</tbody></table></details>`;
}
function gnsSection(num) {
  if (!Object.values(D.gene_claims || {}).some(v => v[0].length)) return "";
  return `<section class="fig"><div class="fighead"><span class="fignum">Figure ${num}</span><h2>The genes the published claims name, and how those claims fared</h2>
  <p>Left: the genes named by the most claims, each bar split by the claims' ratings. Right: the same genes by cell type; a dot's size is the number of claims, its colour the share of the tested ones that held up. Filter by cell type${SPLIT ? " or species" : ""}; click a gene for its page.</p></div>
  ${gnsFigure()}${gnsTable()}</section>`;
}
pages.gene = g => {
  if (!GCONS.length) return genePagePlain(g);
  const G = String(g).toUpperCase(), rows = D.genes.filter(x => x.gene.toUpperCase() === G);
  const [named, insig] = gnsClaimsOf(g);
  const classes = CELLS.filter(c => rows.some(r => r.cell_class === c));
  const cw = 26, rh = 26, lw = 190, th = 120, W = lw + classes.length * cw + 4, H = th + GCONS.length * rh + 4;
  let s = `<svg class="gheat" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img" aria-label="${esc(g)} by cell type">`;
  classes.forEach((c, j) => { const x = lw + j * cw + cw / 2;
    s += `<g transform="translate(${x - 8} ${th - 18})">${glyph(c, 16)}</g><text x="${x}" y="${th - 22}" transform="rotate(-60 ${x} ${th - 22})" font-size="11" fill="var(--ink2)">${esc(cname(c))}</text>`; });
  GCONS.forEach((k, i) => { const y = th + i * rh;
    s += `<text x="${lw - 8}" y="${y + rh / 2 + 4}" text-anchor="end" font-size="12" fill="var(--ink)">${esc(k.label)}</text>`;
    classes.forEach((c, j) => { const r = rows.find(x => x.con === k.code && x.cell_class === c), x = lw + j * cw;
      s += r ? `<rect x="${x + 1}" y="${y + 1}" width="${cw - 2}" height="${rh - 2}" fill="${divColor(r.est, 2)}" data-tip="<b>${esc(r.gene)}</b> in ${esc(cname(c))}, ${esc(k.label)}<br>log2FC ${f2(r.est)} · FDR ${fp(r.fdr)}<br>${r.k} datasets, ${pct(r.frac_dir, 1)}% same direction"/>${r.fdr < 0.05 ? `<circle cx="${x + cw / 2}" cy="${y + rh / 2}" r="2.6" fill="#16181d" opacity=".75" pointer-events="none"/>` : ""}`
        : `<rect x="${x + 1}" y="${y + 1}" width="${cw - 2}" height="${rh - 2}" fill="#fafaf8"/>`; }); });
  s += `</svg>`;
  const top = rows.filter(r => r.fdr < 0.05).sort((a, b) => a.fdr - b.fdr).slice(0, 6);
  return `<div class="crumb"><a href="#genes">Genes</a> ›</div><h1><i>${esc(g)}</i></h1>
  ${top.length ? `<p class="lead">${top.map(r => `${r.est > 0 ? "Up" : "Down"} in ${esc(cname(r.cell_class).toLowerCase())} (${esc((GCONS.find(k => k.code === r.con) || {}).label || r.con)}, log2FC ${f2(r.est)}, ${r.k} datasets)`).join("; ")}.</p>` : ""}
  <section class="card"><h2>Across cell types, in each comparison</h2><p class="sub">Each dataset's donor-level edgeR result, pooled across datasets per cell type. Colour: pooled log2 fold change (red up, blue down); dot: FDR &lt; 0.05; blank: not tested in ≥ 2 datasets or not kept. Mouse and human symbols are matched ignoring case.</p>
  ${classes.length ? `<div class="dpwrap">${s}</div>` : `<div class="empty">Not among the pooled genes.</div>`}</section>
  <section class="card"><h2>Claims naming ${esc(g)} (${named.length})</h2>${claimTable(named.map(id => C[id]).filter(Boolean))}</section>
  ${insig.length ? `<section class="card"><h2>Claims whose gene signatures include ${esc(g)} (${insig.length})</h2>${claimTable(insig.map(id => C[id]).filter(Boolean), {limit: 80})}</section>` : ""}
  ${expGeneSection(g)}`;
};
function genesPagePlain() {
  const all = D.genes.filter(g => g.cell_class === "ALL" && !/^[A-Z]{1,2}\d{5,6}\.\d+$/.test(g.gene)).sort((a, b) => a.fdr - b.fdr);
  const up = all.filter(g => g.est > 0).slice(0, 40), dn = all.filter(g => g.est < 0).slice(0, 40);
  const fig = gnsSection(D.genes.length ? 2 : 1);
  return `<div class="pgwide"><div class="kicker">Genes</div><h1>Genes</h1><p class="lead">${D.genes.length ? "Genes changed consistently across datasets (gene-level meta-analysis), and the claims that name them. Search above, or start from the most consistent changes in all cells." : "The genes the published claims name, how often, in which cell types, and how those claims fared when re-tested across datasets. Search above for any gene, including those only in the gene signatures the claims are tested on."}</p></div>
  ${D.genes.length ? `<section class="card"><div class="two"><div><h3>Most consistently up</h3>${up.map(g => `<a class="chip" href="#gene/${enc(g.gene)}" style="border-color:${divColor(g.est, 1)}">${esc(g.gene)}</a>`).join("")}</div><div><h3>Most consistently down</h3>${dn.map(g => `<a class="chip" href="#gene/${enc(g.gene)}" style="border-color:${divColor(g.est, 1)}">${esc(g.gene)}</a>`).join("")}</div></div></section>` : ""}
  ${fig || (D.genes.length ? "" : `<section class="card"><h3>Genes in the most claim signatures</h3>${Object.entries(D.gene_claims).sort((a, b) => b[1][1].length - a[1][1].length).slice(0, 80).map(([g, [, sg]]) => `<a class="chip" href="#gene/${enc(g)}">${esc(g)} · ${sg.length}</a>`).join("")}</section>`)}`;
};
function genePagePlain(g) {
  const rows = CELLS.map(c => D.genes.find(x => x.gene === g && x.cell_class === c)).filter(Boolean);
  const [named, insig] = gnsClaimsOf(g);
  return `<div class="crumb"><a href="#genes">Genes</a> ›</div><h1>${esc(g)}</h1>
  <section class="card"><h2>Change in ${esc(CASES)} by cell type</h2><p class="sub">Pooled log2 fold change, ${esc(F.case_label || "cases vs controls")}; only cell types where the gene passed the consensus filter are shown.</p>${rows.length ? forest(rows.map(r => ({label: cname(r.cell_class), est: r.est, lo: r.est - 1.96 * r.se, hi: r.est + 1.96 * r.se, sig: r.fdr < 0.05, href: "#cell/" + enc(r.cell_class), tip: tip(`${g} · ${cname(r.cell_class)}`, [`log2FC <b>${f2(r.est)}</b>, FDR ${fp(r.fdr)}`, `${r.k} datasets, ${pct(r.frac_dir, 1)}% same direction`])})), {width: 620, labelW: 170, axis: "log2 fold change"}) : `<div class="empty">Not among the consistently changed genes.</div>`}</section>
  <section class="card"><h2>Claims naming ${esc(g)} (${named.length})</h2>${claimTable(named.map(id => C[id]).filter(Boolean))}</section>
  ${insig.length ? `<section class="card"><h2>Claims whose gene signatures include ${esc(g)} (${insig.length})</h2>${claimTable(insig.map(id => C[id]).filter(Boolean), {limit: 80})}</section>` : ""}
  ${expGeneSection(g)}`;
};

