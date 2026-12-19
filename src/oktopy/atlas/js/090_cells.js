// --- cell types
pages.cells = () => {
  const cells = CELLS.filter(c => D.comp.some(r => r.cell_class === c) || D.prog.some(r => r.cell_class === c) || D.claims.some(x => split(x.cell_types).includes(c === "ALL" ? "All" : c)));
  const fig = typeof cellFigure === "function" && D.claims.some(c => !isF(c) && split(c.cell_types).some(t => t !== "All" && t !== "ALL")) ? cellFigure() : "";
  return `<div class="pgwide"><div class="kicker">Cell types</div><h1>Cell types</h1><p class="lead">${D.comp.length || D.prog.length ? "What happens to each cell type: how its share changes, which programmes switch on or off, which genes and pathways move, and what the literature claims about it." : "What the published claims say about each cell type, and how they fared when re-tested."}</p></div>
  ${fig ? `<section class="fig"><div class="fighead"><span class="fignum">Figure 1</span><h2>Cell by cell</h2><p>The claims about each cell type${SPLIT ? ", by species" : ""}: the arrow is the direction of its share in the supported composition claims, the bar the ratings of all its claims, the number how many claims. Click a row for the cell type.</p></div>${fig}
    <div class="legend">${VORDER.filter(v => D.claims.some(c => !isF(c) && (c.verdict || "Untested") === v)).map(v => `<span><i style="background:${VCOL(v)}"></i>${esc(v)}</span>`).join("")}</div></section>` : ""}
  <h3>Every cell type</h3><div class="grid4">${cells.map(c => { const comp = D.comp.find(r => r.cell_class === c && r.scope === "all regions" && r.contrast === MAIN && r.denominator === "all nuclei");
    const ups = D.prog.filter(r => r.cell_class === c && r.test === MAIN && r.fdr < 0.05);
    const nc = D.claims.filter(x => split(x.cell_types).includes(c === "ALL" ? "All" : c)).length;
    return `<div class="ccard" data-href="#cell/${enc(c)}"><div class="n">${c === "ALL" ? "" : glyph(c, 20) + " "}${esc(cname(c))}</div>${D.comp.length ? `<div class="sub">${comp ? `share ${comp.est > 0 ? "up" : "down"} ${f2(Math.abs(comp.est))} logit${comp.fdr < 0.05 ? " (FDR &lt; 0.05)" : " (n.s.)"}` : "share not estimated"}</div>` : ""}
    <div class="sub">${D.prog.length ? `${ups.length} programmes changed · ` : ""}${nc} claims</div></div>`; }).join("")}</div>`;
};
pages.cell = c => {
  const st = {contrast: MAIN};
  const compRowsC = ["all nuclei", "non-neuronal nuclei", "all neurons"].flatMap(den => (F.comp_scopes || [...new Set(D.comp.map(r => r.scope))]).map(sc => { const r = D.comp.find(x => x.cell_class === c && x.scope === sc && x.denominator === den && x.contrast === st.contrast);
    return r && {label: `${sc} · ${den}`, est: r.est, lo: r.est - 1.96 * r.se, hi: r.est + 1.96 * r.se, sig: r.fdr < 0.05, tip: tip(`${cname(c)} · ${sc}`, [`${den}: Δ logit <b>${f2(r.est)}</b>`, `FDR ${fp(r.fdr)} · ${r.k} datasets`])}; })).filter(Boolean);
  const progs = D.prog.filter(r => r.cell_class === c && r.test === MAIN).sort((a, b) => b.est - a.est);
  const CLONE = /^[A-Z]{1,2}\d{5,6}\.\d+$/;
  const genes = D.genes.filter(g => g.cell_class === c && g.fdr < 0.05 && !CLONE.test(g.gene) && (!g.con || g.con === geneState.con));
  const up = genes.filter(g => g.est > 0).sort((a, b) => b.est - a.est).slice(0, 15), dn = genes.filter(g => g.est < 0).sort((a, b) => a.est - b.est).slice(0, 15);
  const gs = D.gsea.filter(g => g.cell_class === c);
  const gen = D.gen.filter(g => g.cell_class === c && g.k >= 3 && !(F.overlap_sets || []).includes(g.set_type));
  const claimLabel = c === "ALL" ? "All" : c;
  const cl = claimsAbout(x => split(x.cell_types).includes(claimLabel));
  const geneBar = list => hbars(list.map(g => ({label: g.gene, v: g.est, href: "#gene/" + enc(g.gene), tip: tip(g.gene, [`log fold change <b>${f2(g.est)}</b>, FDR ${fp(g.fdr)}`, `${g.k} datasets, ${pct(g.frac_dir, 1)}% same direction`])})), {width: 360, labelW: 90, rowH: 19, axis: "pooled log2 fold change"});
  return `<div class="crumb"><a href="#cells">Cell types</a> ›</div><h1>${c === "ALL" ? "" : glyph(c, 30) + " "}${esc(cname(c))}</h1>
  ${D.comp.length || D.prog.length ? `<section class="card"><div class="two"><div><h2>Share of nuclei</h2><p class="sub">${esc(F.case_label || "cases vs controls")}, by region group and denominator.</p>${compRowsC.length ? forest(compRowsC, {width: 560, labelW: 230, axis: "Δ logit share (case − control)"}) : `<div class="empty">Not estimated for this cell type.</div>`}</div>
  <div><h2>Programmes</h2><p class="sub">${esc(F.case_label || "cases vs controls")} (Hedges' g). Faded: FDR ≥ 0.05.</p>${progs.length ? hbars(progs.map(r => ({label: pname(r.programme), v: r.est, sig: r.fdr < 0.05, tip: progTip(r), href: "#programme/" + enc(r.programme) + "/" + enc(c)})), {width: 520, labelW: 270, rowH: 20, axis: "Hedges' g"}) : `<div class="empty">No programme scores.</div>`}</div></div></section>` : ""}
  ${D.genes.length ? `<section class="card"><h2>Genes most consistently changed</h2><p class="sub">Gene-level meta-analysis across datasets (all regions), FDR &lt; 0.05; ${genes.length} named genes (unnamed lncRNA clones hidden). Click a gene.</p>
  <div class="two"><div><h3>Up in ${esc(CASES)}</h3>${up.length ? geneBar(up) : `<div class="empty">none</div>`}</div><div><h3>Down in ${esc(CASES)}</h3>${dn.length ? geneBar(dn) : `<div class="empty">none</div>`}</div></div></section>` : ""}
  ${gs.length ? `<section class="card"><h2>Pathways</h2><p class="sub">Gene-set enrichment on the pooled gene ranking (Hallmark, Reactome; FDR &lt; 0.05). Bars: normalised enrichment score.</p>${hbars(gs.sort((a, b) => b.nes - a.nes).map(g => ({label: g.term.length > 52 ? g.term.slice(0, 50) + "…" : g.term, v: g.nes, tip: tip(g.term, [`${g.library} · NES <b>${f2(g.nes)}</b>, FDR ${fp(g.fdr)}`])})), {width: 820, labelW: 380, rowH: 19, axis: "NES"})}</section>` : ""}
  ${gen.length ? `<section class="card"><h2>Genetic risk</h2>${hbars(gen.map(g => ({label: SETNAME(g.set_type), v: g.z ?? 0, sig: g.p < 0.05, color: (g.z ?? 0) > 0 ? css("--pos") : css("--none"), tip: tip(SETNAME(g.set_type), [`z ${f2(g.z)}, p ${fp(g.p)}, ${g.k} datasets`])})), {width: 760, labelW: 380, axis: "combined z"})}</section>` : ""}
  ${mkCellCard(c)}
  <section class="card"><h2>Published claims about ${esc(cname(c).toLowerCase())} (${cl.length})</h2>${claimTable(cl)}</section>`;
};
// ------------------------------------------------------------------ markers used to identify a cell type (oktopy.markers)
// Class markers across papers with their consensus, each paper's subclasses, and one heatmap of the subclass records
// of the class (Jaccard of their gene sets, computed by the store). Subclass labels of different papers are never
// assumed to be the same population: they are compared only through their genes.
const mkState = {order: "dataset", sel: {}};  // heatmap ordering: dataset | descriptor; selected subclass per class
const mkGroup = r => r.datasets.length ? r.datasets.join(" / ") : mkPaper(r.paper);
const mkRowLabel = r => `${mkGroup(r)}: ${r.label}`;
function mkSimMap() {
  if (MK._sim) return MK._sim;
  const o = {}; (MK.similarity || []).forEach(([a, b, j, n, sh]) => { o[a + "|" + b] = o[b + "|" + a] = {j, n, sh}; });
  return (MK._sim = o);
}
function mkSubs(c) {
  const l = (MK?.by_class?.[c] || []).map(k => ({id: k, ...MK.records[k]})).filter(r => r.level === "subclass");
  const byDs = (a, b) => mkGroup(a).localeCompare(mkGroup(b)) || a.id.localeCompare(b.id, undefined, {numeric: true});
  if (mkState.order !== "descriptor") return l.sort(byDs);
  return l.sort((a, b) => (!a.dnorm - !b.dnorm) || String(a.dnorm).localeCompare(String(b.dnorm)) || byDs(a, b));
}
// subclasses of other datasets (and other papers) closest to one subclass: [{r, j, n, sh}], most similar first
function mkMatches(c, id) {
  const S = mkSimMap(), me = MK.records[id]; if (!me) return [];
  return mkSubs(c).filter(r => r.id !== id && r.paper !== me.paper && mkGroup(r) !== mkGroup(me) && S[id + "|" + r.id]?.n > 0)
    .map(r => ({r, ...S[id + "|" + r.id]})).sort((a, b) => b.j - a.j || b.n - a.n).slice(0, 8);
}
function mkHeatmap(c) {
  const l = mkSubs(c); if (l.length < 2) return "";
  const S = mkSimMap(), n = l.length, cw = Math.max(7, Math.min(16, Math.floor(640 / n))), lw = Math.min(300, 30 + 6.2 * Math.max(...l.map(r => mkRowLabel(r).length))), th = Math.min(200, 20 + 5.2 * Math.max(...l.map(r => r.label.length)));
  const W = lw + n * cw + 10, H = th + n * cw + 6, fs = cw < 11 ? 9 : 10.5, key = r => mkState.order === "descriptor" ? (r.dnorm || "no descriptor") : mkGroup(r);
  let s = `<svg class="mkhm" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img" aria-label="Similarity of the subclasses' marker genes">`;
  l.forEach((r, j) => { const x = lw + j * cw + cw / 2 + 3; s += `<text x="${x}" y="${th - 6}" transform="rotate(-60 ${x} ${th - 6})" font-size="${fs}" fill="var(--ink2)" data-tip="${esc(mkRowLabel(r))}">${esc(r.label)}</text>`; });
  l.forEach((a, i) => { const y = th + i * cw;
    s += `<text x="${lw - 6}" y="${y + cw / 2 + 3.5}" font-size="${fs}" text-anchor="end" fill="var(--ink)" data-tip="${esc(mkRowLabel(a))}${a.descriptor ? ` (${esc(a.descriptor)})` : ""}<br>${esc(a.genes.join(", "))}">${esc(mkRowLabel(a).length > 46 ? mkRowLabel(a).slice(0, 45) + "…" : mkRowLabel(a))}</text>`;
    l.forEach((b, j) => { const x = lw + j * cw, v = a.id === b.id ? {j: 1, n: a.genes.length, sh: a.genes} : S[a.id + "|" + b.id];
      const tipT = v ? `<b>${esc(mkRowLabel(a))}</b> × <b>${esc(mkRowLabel(b))}</b><br>Jaccard ${(+v.j).toFixed(2)} · ${v.n} shared gene${v.n === 1 ? "" : "s"}${v.sh?.length ? ": " + esc(v.sh.join(", ")) : ""}` : `<b>${esc(mkRowLabel(a))}</b> × <b>${esc(mkRowLabel(b))}</b><br>not compared (another species)`;
      s += `<rect x="${x}" y="${y}" width="${cw}" height="${cw}" fill="${v ? ctSeq(v.j) : "var(--grid)"}" stroke="#fff" stroke-width=".4" data-tip="${tipT}"/>`; }); });
  // lines between the groups (datasets, or descriptors)
  l.forEach((r, i) => { if (i && key(r) !== key(l[i - 1])) { const p = i * cw; s += `<line x1="${lw}" x2="${lw + n * cw}" y1="${th + p}" y2="${th + p}" stroke="var(--ink2)" stroke-width=".8"/><line y1="${th}" y2="${th + n * cw}" x1="${lw + p}" x2="${lw + p}" stroke="var(--ink2)" stroke-width=".8"/>`; } });
  return `<div class="ctwrap">${s}</svg></div><div class="legend"><span>Shared marker genes (Jaccard): ${[0, .25, .5, .75, 1].map(v => `<i style="background:${ctSeq(v)}"></i>${v}`).join(" ")}</span><span>Lines separate ${mkState.order === "descriptor" ? "descriptors" : "datasets (or papers)"}</span></div>`;
}
function mkSelect(c) {
  const l = mkSubs(c); if (l.length < 2) return "";
  const sel = MK.records[mkState.sel[c]] ? mkState.sel[c] : l[0].id, m = mkMatches(c, sel);
  return `<div class="mksel"><label class="sub">Closest subclasses in other datasets to <select data-mksel="${esc(c)}">${l.map(r => `<option value="${esc(r.id)}"${r.id === sel ? " selected" : ""}>${esc(mkRowLabel(r))}</option>`).join("")}</select></label>
    ${m.length ? `<table class="cttab mkmatch"><thead><tr><th>Subclass</th><th class="num">Jaccard</th><th>Shared genes</th></tr></thead><tbody>${m.map(x => `<tr><td>${esc(mkRowLabel(x.r))}${x.r.descriptor ? ` <span class="sub">(${esc(x.r.descriptor)})</span>` : ""}</td><td class="num">${(+x.j).toFixed(2)}</td><td>${x.sh.map(g => `<i>${esc(g)}</i>`).join(", ")}</td></tr>`).join("")}</tbody></table>` : `<p class="sub mknomatch">No subclass of another dataset shares a marker gene with it.</p>`}</div>`;
}
function mkCellCard(c) {
  const ids = MK?.by_class?.[c] || []; if (!ids.length) return "";
  const recs = ids.map(k => ({id: k, ...MK.records[k]})), summ = MK.classes?.[c] || {}, sps = Object.keys(summ).sort();
  const classPart = sps.length ? sps.map(sp => { const s = summ[sp];
    const genes = s.genes.map(([g, k, ps, ds]) => `<tr><td><i>${esc(g)}</i></td><td class="num">${k} of ${s.n_papers}</td><td>${ps.map(p => esc(mkPaper(p))).join(", ")}${ds.length ? ` <span class="sub">(${ds.map(esc).join(", ")})</span>` : ""}</td></tr>`).join("");
    return `${sps.length > 1 ? `<h4>${esc(sp)}</h4>` : ""}<p class="mkcons">Consensus${s.n_papers > 1 ? ` (named by at least half of the ${s.n_papers} papers, and by at least 2)` : ""}: ${s.consensus.length ? s.consensus.map(g => `<b><i>${esc(g)}</i></b>`).join(", ") : `<span class="sub">no gene is named by ${s.n_papers > 1 ? "at least half of the papers and by at least 2" : "two papers"}</span>`}</p>
      <details${s.genes.length <= 12 ? " open" : ""}><summary class="sub" style="cursor:pointer">Every gene (${s.genes.length}), by number of papers · ${esc(sp)}</summary><table class="cttab mkgenes"><thead><tr><th>Gene</th><th class="num">Papers</th><th>Which papers (datasets)</th></tr></thead><tbody>${genes}</tbody></table></details>`; }).join("")
    : `<p class="sub">No paper names markers for the class as a whole, only for its subclasses.</p>`;
  const subs = recs.filter(r => r.level === "subclass"), byP = {}; subs.forEach(r => (byP[r.paper] ??= []).push(r));
  const subPart = Object.keys(byP).sort((a, b) => mkPaper(a).localeCompare(mkPaper(b))).map(p => { const l = byP[p];
    return `<div class="mkpaper"><div class="mkph">${esc(mkPaper(p))}${l[0].datasets.length ? ` <span class="sub">· ${l[0].datasets.map(esc).join(", ")}</span>` : ` <span class="sub">· data not in this atlas</span>`}</div>${l.map(r => `<div class="mkrec" data-tip="${esc(r.location)}${r.quote ? `<br>“${esc(r.quote)}”` : ""}"><span class="mklab">${esc(r.label)}${r.descriptor ? ` <span class="sub">(${esc(r.descriptor)})</span>` : ""}</span>: ${r.genes.map(g => `<i>${esc(g)}</i>`).join(", ")}</div>`).join("")}</div>`; }).join("");
  const ord = [["dataset", "by dataset"], ["descriptor", "by descriptor"]].map(([k, x]) => `<button data-mkorder="${k}" class="${k === mkState.order ? "on" : ""}">${x}</button>`).join("");
  const hm = mkHeatmap(c);
  return `<section class="card mkcard" data-cell="${esc(c)}"><h2>Markers used to identify ${esc(cname(c).toLowerCase())}</h2><p class="sub">The genes each paper's text names for the class and its subclasses (Results and Methods; figures and supplementary tables are not read). Shown, never rated. A subclass name in one paper is not assumed to be the same population as the same name in another: subclasses are compared only through their genes.</p>
  <h3>Class markers</h3>${classPart}
  ${subs.length ? `<h3>Subclasses, by paper</h3><div class="mkpapers">${subPart}</div>` : ""}
  ${hm ? `<div class="sechead"><div><h3>Subclasses compared across datasets</h3><p class="sub">Each row and column is one subclass record (dataset or paper: label); the colour is the share of marker genes two subclasses have in common (Jaccard). Only subclasses of the same species are compared.</p></div><div class="ctseg">${ord}</div></div>${hm}${mkSelect(c)}` : ""}</section>`;
}
document.addEventListener("click", e => { const b = e.target.closest?.("[data-mkorder]"); if (!b) return;
  mkState.order = b.dataset.mkorder; const sec = b.closest("section.mkcard"); if (!sec) return;
  const w = document.createElement("div"); w.innerHTML = mkCellCard(sec.dataset.cell); sec.replaceWith(w.firstElementChild); });
document.addEventListener("change", e => { const s = e.target.closest?.("[data-mksel]"); if (!s) return;
  mkState.sel[s.dataset.mksel] = s.value; const sec = s.closest("section.mkcard"); if (!sec) return;
  const w = document.createElement("div"); w.innerHTML = mkCellCard(sec.dataset.cell); sec.replaceWith(w.firstElementChild); });
