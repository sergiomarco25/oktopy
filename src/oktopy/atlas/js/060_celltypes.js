// ------------------------------------------------------------------ cell-type report of a dataset (results/celltypes, oktopy celltypes)
// Reads the 0.10 schema (z, degs, annotation.kind/confusion/labels/flagged) and the earlier one (classes, genes, mean,
// frac, n_cells, gene_class, annotation.mapping/marker_check), so reports written by a project's own script still render.
const CT = D.celltypes || {};
const ctState = {view: "heatmap", lit: true};  // genes section: heatmap | dots; lit: the authors' markers highlighted
// the authors' marker records (oktopy.markers): records by id, ids by dataset and by class
const MK = D.markers || null;
const mkPaper = p => MK?.papers?.[p] || (P[p] ? `${P[p].first_author || p} ${P[p].year ? Math.round(P[p].year) : ""}`.trim() : p);
const mkOfDs = id => MK ? (MK.by_dataset[id] || []).map(k => ({id: k, ...MK.records[k]})) : [];
// {gene + NUL + class: [records]} for the records linked to a dataset: the authors' markers of each class
function mkPairs(id) { const o = {}; mkOfDs(id).forEach(r => r.genes.forEach(g => (o[g + "\u0000" + r.cls] ??= []).push(r))); return o; }
// a gene label of the heatmap or dot plot: bold green when the switch is on and a record of this dataset names the gene
// for the class its column is grouped under (gene_class)
function ctGeneLabel(t, g, lit, x, y, fs) {
  const hit = lit[g + "\u0000" + (t.gene_class?.[g] ?? "")];
  const tipText = hit ? hit.map(r => `authors' marker of ${esc(r.data_label || r.label)} (${esc(mkPaper(r.paper))}, ${esc(r.location)})`).join("<br>") : "";
  return `<text x="${x}" y="${y}" transform="rotate(-60 ${x} ${y})" font-size="${fs}" font-style="italic"${hit ? ` class="mkhit" font-weight="700" fill="var(--good)" data-tip="<b>${esc(g)}</b><br>${tipText}"` : ` fill="var(--ink2)"`}>${esc(g)}</text>`;
}
const ctPct = v => v == null ? "–" : Math.round(100 * v) + "%";
function ctKind(t) {
  const a = t.annotation || {};
  if (a.kind) return a.kind;
  const m = a.mapping || [];
  return m.length && m.every(r => /^leiden_/.test(r[0])) ? "leiden" : m.length ? "author" : "none";
}
function ctZ(t) {
  if (t.z) return t.z;
  const n = t.classes.length;
  return t.classes.map((c, i) => t.genes.map((g, j) => { const col = t.mean.map(r => r[j]), mu = col.reduce((a, b) => a + b, 0) / n, sd = Math.sqrt(col.reduce((a, b) => a + (b - mu) ** 2, 0) / n) || 1; return (t.mean[i][j] - mu) / sd; }));
}
// diverging ramp for z: blue (below the mean of the classes) - near white - red (above)
function ctZcol(z) {
  const k = Math.max(-1, Math.min(1, z / 2.5)), w = [247, 247, 245], to = k < 0 ? [43, 92, 158] : [180, 48, 47], a = Math.abs(k);
  return `rgb(${w.map((x, i) => Math.round(x + (to[i] - x) * a)).join(",")})`;
}
const ctSeq = f => { const a = [247, 247, 245], b = [29, 79, 145], k = Math.max(0, Math.min(1, f)); return `rgb(${a.map((x, i) => Math.round(x + (b[i] - x) * k)).join(",")})`; };

// DEG heatmap: classes x genes, genes grouped by the class they mark (a colour band above), z-scored mean expression
function ctHeatmap(id) {
  const t = CT[id]; if (!t || !t.genes?.length) return `<p class="sub">No genes to show.</p>`;
  const z = ctZ(t), ng = t.genes.length, lw = 178, cw = Math.max(9, Math.min(18, Math.floor((1090 - lw) / ng))), rh = 19, th = 76, W = lw + ng * cw + 8, H = th + t.classes.length * rh + 6;
  const deg = {}; Object.entries(t.degs || {}).forEach(([c, l]) => l.forEach(r => deg[r[0]] = r));
  const fs = cw < 12 ? 9.5 : 11;
  let s = `<svg class="cthm" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img" aria-label="Top genes of each cell class">`;
  // class bands over the genes each class marks
  let j0 = 0;
  t.genes.forEach((g, j) => { const c = t.gene_class?.[g], nx = t.gene_class?.[t.genes[j + 1]];
    if (nx !== c || j === ng - 1) { s += `<rect x="${lw + j0 * cw + .5}" y="${th - 5}" width="${(j - j0 + 1) * cw - 1}" height="4" fill="${cellCol(c)}" data-tip="${esc(c || "")}"/>`; j0 = j + 1; } });
  const lit = ctState.lit ? mkPairs(id) : {};
  t.genes.forEach((g, j) => { s += ctGeneLabel(t, g, lit, lw + j * cw + cw / 2 + 3, th - 9, fs); });
  t.classes.forEach((c, i) => { const y = th + i * rh;
    s += `<g transform="translate(2 ${y + 1.5})">${glyph(c, 15)}</g><text x="21" y="${y + rh / 2 + 4}" font-size="12" fill="var(--ink)">${esc(c)}</text><text x="${lw - 6}" y="${y + rh / 2 + 4}" font-size="10" text-anchor="end" fill="var(--muted)">${(t.n_cells?.[c] ?? "").toLocaleString()}</text>`;
    t.genes.forEach((g, j) => { const x = lw + j * cw, own = t.gene_class?.[g] === c, d = deg[g];
      const tip = `<b>${esc(g)}</b> in ${esc(c)}<br>z ${z[i][j].toFixed(2)} · mean ${(+t.mean[i][j]).toFixed(2)} log1p CP10k · ${ctPct(t.frac?.[i]?.[j])} of cells` + (d && own ? `<br>top gene of ${esc(c)}: log2 FC ${d[1]}, in ${ctPct(d[2])} vs ${ctPct(d[3])} outside` : t.gene_class?.[g] ? `<br>marks ${esc(t.gene_class[g])}` : "");
      s += `<rect x="${x}" y="${y}" width="${cw}" height="${rh}" fill="${ctZcol(z[i][j])}"${own ? ` stroke="var(--ink)" stroke-width=".8"` : ""} data-tip="${tip}"/>`; }); });
  s += `</svg>`;
  const sw = [-2.5, -1.25, 0, 1.25, 2.5].map(v => `<i style="background:${ctZcol(v)}"></i>${v > 0 ? "+" : ""}${v}`).join(" ");
  return `<div class="ctwrap">${s}</div><div class="legend"><span>Expression relative to the other classes (z): ${sw}</span><span>Outlined: the class the gene marks</span></div>`;
}
// the earlier dot plot (share of cells and mean expression), kept behind the toggle
function dotplot(ds) {
  const t = CT[ds]; if (!t || !t.genes?.length) return "";
  const cw = 19, rh = 21, lw = 190, th = 74, W = lw + t.genes.length * cw + 10, H = th + t.classes.length * rh + 8;
  const gmax = t.genes.map((g, j) => Math.max(1e-9, ...t.classes.map((c, i) => t.mean[i][j]))), lit = ctState.lit ? mkPairs(ds) : {};
  let s = `<svg class="dotplot" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img" aria-label="Genes by cell class">`;
  t.genes.forEach((g, j) => { s += ctGeneLabel(t, g, lit, lw + j * cw + cw / 2, th - 6, 11); });
  t.classes.forEach((c, i) => { const y = th + i * rh + rh / 2;
    s += `<g transform="translate(4 ${y - 8})">${glyph(c, 16)}</g><text x="24" y="${y + 4}" font-size="12" fill="var(--ink)">${esc(c)}</text><text x="${lw - 8}" y="${y + 4}" font-size="10.5" text-anchor="end" fill="var(--muted)">${(t.n_cells?.[c] ?? "").toLocaleString()}</text>`;
    t.genes.forEach((g, j) => { const x = lw + j * cw + cw / 2, f = t.frac[i][j], r = Math.sqrt(Math.max(0, f)) * 8.5;
      if (r > .4) s += `<circle cx="${x}" cy="${y}" r="${r.toFixed(2)}" fill="${ctSeq(t.mean[i][j] / gmax[j])}" data-tip="<b>${esc(g)}</b> in ${esc(c)}<br>${Math.round(100 * f)}% of cells · mean ${(+t.mean[i][j]).toFixed(2)} log1p CP10k"/>`; }); });
  s += `</svg>`;
  const sz = [.25, .5, .75, 1].map(f => `<span><svg width="20" height="20"><circle cx="10" cy="10" r="${(Math.sqrt(f) * 8.5).toFixed(1)}" fill="var(--ink2)"/></svg>${f * 100}%</span>`).join("");
  return `<div class="ctwrap">${s}</div><div class="legend">Share of cells expressing: ${sz}<span style="margin-left:14px">Mean expression, scaled per gene: <i style="background:${ctSeq(.1)}"></i>low <i style="background:${ctSeq(1)}"></i>high</span></div>`;
}
// short key-value strip: how the classes were made
function ctStrip(id) {
  const t = CT[id], a = t.annotation || {}, k = ctKind(t), mc = a.marker_check;
  const items = [["Labels", k === "leiden" ? `no author labels; ${a.n_clusters || (a.mapping || []).length} Leiden clusters labelled by markers` : k === "author" ? `${a.n_author_labels || ""} author labels → ${t.classes.length} classes` : "no author labels"]];
  if (mc && mc.value != null) items.push(["Marker agreement", `<b>${typeof mc.value === "number" && mc.value <= 1 ? ctPct(mc.value) : esc(mc.value)}</b>`]);
  if (a.flagged) items.push([k === "leiden" ? "Clusters flagged" : "Labels flagged", `${a.flagged.length}`]);
  if (t.n_cells_total) items.push(["Cells", (+t.n_cells_total).toLocaleString()]);
  if (t.n_genes) items.push(["Genes measured", (+t.n_genes).toLocaleString()]);
  const notes = [a.method, a.notes, a.notes_engine].filter(Boolean).map(esc).join(" ");
  return `<div class="ctstrip">${items.map(([x, v]) => `<span><em>${esc(x)}</em>${v.startsWith("<b>") ? v : esc(v)}</span>`).join("")}</div>${notes ? `<p class="ctnote">${notes}</p>` : ""}`;
}
// alluvial: authors' labels (largest 14, the rest grouped) -> harmonised classes, band width = cells
function ctAlluvial(id) {
  const t = CT[id], m = (t.annotation?.mapping || []).filter(r => +r[2] > 0); if (!m.length) return "";
  const byL = {}; m.forEach(([l, , n]) => byL[l] = (byL[l] || 0) + +n);
  const top = Object.entries(byL).filter(([l]) => l !== "(other labels)").sort((a, b) => b[1] - a[1]).slice(0, 14).map(([l]) => l);
  const nOther = Object.keys(byL).length - top.length, OTH = `other labels (${nOther})`;
  const flows = {}; m.forEach(([l, c, n]) => { const L = top.includes(l) ? l : OTH, k = L + "\u0000" + c; flows[k] = (flows[k] || 0) + +n; });
  const lefts = [...top, ...(nOther ? [OTH] : [])], order = [...t.classes, "Unknown"], rights = [...new Set(m.map(r => r[1]))].sort((a, b) => (order.indexOf(a) + 1 || 99) - (order.indexOf(b) + 1 || 99));
  const tot = m.reduce((s, r) => s + +r[2], 0), gap = 5, H = Math.max(260, Math.min(640, 26 * Math.max(lefts.length, rights.length))), W = 1000, LW = 250, RW = 210, nw = 9;
  const k = (H - 8 - gap * (Math.max(lefts.length, rights.length) - 1)) / tot;
  const place = (names, sizes) => { let y = 4; const o = {}; names.forEach(n => { const h = Math.max(1.5, sizes[n] * k); o[n] = {y, h, off: 0}; y += h + gap; }); return o; };
  const lsz = {}, rsz = {}; Object.entries(flows).forEach(([key, n]) => { const [l, c] = key.split("\u0000"); lsz[l] = (lsz[l] || 0) + n; rsz[c] = (rsz[c] || 0) + n; });
  const LP = place(lefts, lsz), RP = place(rights, rsz), x0 = LW + nw, x1 = W - RW, xm = (x0 + x1) / 2;
  const fl = Object.entries(flows).map(([key, n]) => { const [l, c] = key.split("\u0000"); return {l, c, n}; }).sort((a, b) => lefts.indexOf(a.l) - lefts.indexOf(b.l) || rights.indexOf(a.c) - rights.indexOf(b.c));
  const yr = {}; rights.forEach(c => yr[c] = RP[c].y);
  // right ends ordered by left node so bands do not cross needlessly
  const rEnd = new Map(); [...fl].sort((a, b) => rights.indexOf(a.c) - rights.indexOf(b.c) || lefts.indexOf(a.l) - lefts.indexOf(b.l)).forEach(f => { const h = f.n / rsz[f.c] * RP[f.c].h; rEnd.set(f, [yr[f.c], h]); yr[f.c] += h; });
  let s = `<svg class="ctalluv" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img" aria-label="Authors' labels to cell classes">`;
  fl.forEach(f => { const P = LP[f.l], h0 = f.n / lsz[f.l] * P.h, a0 = P.y + P.off; P.off += h0; const [a1, h1] = rEnd.get(f);
    s += `<path d="M${x0},${a0}C${xm},${a0} ${xm},${a1} ${x1},${a1}L${x1},${a1 + h1}C${xm},${a1 + h1} ${xm},${a0 + h0} ${x0},${a0 + h0}Z" fill="${cellCol(f.c)}" fill-opacity=".42" data-tip="<b>${esc(f.l)}</b> → ${esc(f.c)}<br>${f.n.toLocaleString()} cells"/>`; });
  lefts.forEach(l => { const P = LP[l]; s += `<rect x="${LW}" y="${P.y}" width="${nw}" height="${P.h}" fill="var(--ink2)"/>${P.h >= 7 || lefts.length <= 16 ? `<text x="${LW - 6}" y="${P.y + P.h / 2 + 4}" font-size="11.5" text-anchor="end" fill="var(--ink)">${esc(l.length > 34 ? l.slice(0, 33) + "…" : l)} <tspan fill="var(--muted)" font-size="10">${lsz[l].toLocaleString()}</tspan></text>` : ""}`; });
  rights.forEach(c => { const P = RP[c]; s += `<rect x="${x1}" y="${P.y}" width="${nw}" height="${P.h}" fill="${cellCol(c)}"/><text x="${x1 + nw + 6}" y="${P.y + P.h / 2 + 4}" font-size="11.5" fill="var(--ink)">${esc(c)} <tspan fill="var(--muted)" font-size="10">${rsz[c].toLocaleString()}</tspan></text>`; });
  return `<div class="ctwrap">${s + "</svg>"}</div>`;
}
// confusion matrix: harmonised class (rows) x per-cell marker call (columns), row shares; diagonal = agreement
function ctConfusion(id) {
  const cm = CT[id].annotation?.confusion; if (!cm) return "";
  const cw = 22, rh = 20, lw = 170, th = 108, aw = 46, W = lw + cm.cols.length * cw + aw + 8, H = th + cm.rows.length * rh + 6;
  let s = `<svg class="ctcm" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img" aria-label="Harmonised class against marker call">`;
  cm.cols.forEach((c, j) => { const x = lw + j * cw + cw / 2 + 3; s += `<text x="${x}" y="${th - 6}" transform="rotate(-60 ${x} ${th - 6})" font-size="10.5" fill="var(--ink2)">${esc(c)}</text>`; });
  s += `<text x="${lw + cm.cols.length * cw + aw - 2}" y="${th - 6}" font-size="10" text-anchor="end" fill="var(--muted)">agree</text>`;
  cm.rows.forEach((r, i) => { const y = th + i * rh, tot = cm.n[i].reduce((a, b) => a + b, 0);
    s += `<text x="${lw - 6}" y="${y + rh / 2 + 4}" font-size="11.5" text-anchor="end" fill="var(--ink)">${esc(r)}</text>`;
    cm.cols.forEach((c, j) => { const f = cm.frac[i][j], x = lw + j * cw, diag = r === c;
      s += `<rect x="${x}" y="${y}" width="${cw}" height="${rh}" fill="${ctSeq(f)}"${diag ? ` stroke="var(--ink)" stroke-width="1"` : ` stroke="#fff" stroke-width=".5"`} data-tip="<b>${esc(r)}</b>: ${cm.n[i][j].toLocaleString()} of ${tot.toLocaleString()} checked cells (${ctPct(f)}) called <b>${esc(c)}</b> by markers"/>`;
      if (f >= .1) s += `<text x="${x + cw / 2}" y="${y + rh / 2 + 3.5}" font-size="9" text-anchor="middle" fill="${f > .55 ? "#fff" : "var(--ink)"}" pointer-events="none">${Math.round(100 * f)}</text>`; });
    const ag = cm.agree?.[i]; s += `<text x="${lw + cm.cols.length * cw + aw - 2}" y="${y + rh / 2 + 4}" font-size="11" text-anchor="end" fill="${ag >= .7 ? "var(--good)" : ag >= .4 ? "var(--warn)" : "var(--crit)"}">${ctPct(ag)}</text>`; });
  return `<div class="ctwrap">${s}</svg></div>`;
}
function ctFlagged(id) {
  const a = CT[id].annotation || {}, l = a.flagged || [], lab = ctKind(CT[id]) === "leiden" ? "Cluster" : "Authors' label";
  const all = a.labels || [];
  return (l.length ? `<table class="cttab"><thead><tr><th>${lab}</th><th>Class given</th><th class="num">Checked</th><th class="num">Agree</th><th>Markers say</th></tr></thead><tbody>${l.map(([x, c, n, ag, mm]) => `<tr><td>${esc(x)}</td><td>${glyph(c, 12)} ${esc(c)}</td><td class="num">${(+n).toLocaleString()}</td><td class="num">${ctPct(ag)}</td><td>${glyph(mm, 12)} ${esc(mm)}</td></tr>`).join("")}</tbody></table>` : `<p class="sub">No label with at least 30 checked cells has under half of them agreeing.</p>`)
    + (all.length ? `<details><summary class="sub" style="cursor:pointer">Every ${lab.toLowerCase()} (${all.length})</summary><table class="cttab"><thead><tr><th>${lab}</th><th>Class</th><th class="num">Cells</th><th class="num">Agree</th><th>Markers say</th></tr></thead><tbody>${all.map(([x, c, n, nc, ag, mm, ms]) => `<tr><td>${esc(x)}</td><td>${glyph(c, 12)} ${esc(c)}</td><td class="num">${(+n).toLocaleString()}</td><td class="num"><span class="ctbar"><i style="width:${Math.round(40 * ag)}px"></i></span>${ctPct(ag)}</td><td>${esc(mm)} <span class="sub">${ctPct(ms)}</span></td></tr>`).join("")}</tbody></table></details>` : "");
}
// the annotation account (alluvial, confusion matrix, flagged labels)
function ctAnnotationSection(id) {
  const t = CT[id]; if (!t) return "";
  const a = t.annotation || {}, k = ctKind(t), mc = a.marker_check;
  const flow = k === "author" ? `<h3>Authors' labels → harmonised classes</h3><p class="sub">Each band is the cells of one authors' label given one class; the largest 14 labels are named, the rest grouped. Hover a band for its cells.</p>${ctAlluvial(id)}`
    : `<p class="ctnolab">${k === "leiden" ? "No author labels; Leiden clusters labelled by markers." : "No author labels."}</p>`;
  const check = a.confusion ? `<div class="two ctcheck"><div><h3>${k === "leiden" ? "Per-cell marker call vs the cluster's class" : "Harmonised class vs an independent marker call"}</h3><p class="sub">Rows: the class each cell was given; columns: the class its own markers score highest (config/harmonise.toml); shares per row, the outlined diagonal is agreement${k === "leiden" ? " (a consistency check of the same markers, not an independent confirmation)" : ""}.</p>${ctConfusion(id)}</div>
    <div><h3>${k === "leiden" ? "Clusters" : "Labels"} whose markers disagree</h3>${ctFlagged(id)}</div></div>`
    : mc ? `<h3>Marker check</h3><p class="sub">${esc(mc.text || mc.metric || "")}</p>` : "";
  const table = !a.confusion && (a.mapping || []).length ? `<details><summary class="sub" style="cursor:pointer">The labels and the class each was given (${a.mapping.length})</summary><table class="cttab"><thead><tr><th>Label</th><th>Class</th><th class="num">Cells</th></tr></thead><tbody>${a.mapping.map(([l, c, n]) => `<tr><td>${esc(l)}</td><td>${glyph(c, 12)} ${esc(c)}</td><td class="num">${(+n).toLocaleString()}</td></tr>`).join("")}</tbody></table></details>` : "";
  return `<section class="card ctsec"><h2>How the cells were annotated</h2>${ctStrip(id)}${flow}${check}${table}</section>`;
}
// the markers the authors of the dataset's source paper(s) used: each class record, then its subclass records, as
// "label: genes" with the location. Every gene bold, bold green when it is also a top DEG of that class here.
function ctMarkerList(id) {
  if (!MK) return "";
  const recs = mkOfDs(id);
  if (!recs.length) return `<div class="mklist"><h3>Markers the authors used</h3><p class="sub mknone">No marker records: the dataset's source paper is not in the inventory.</p></div>`;
  const t = CT[id] || {}, deg = {}; Object.entries(t.degs || {}).forEach(([c, l]) => deg[c] = new Set(l.map(r => r[0])));
  const order = [...(t.classes || [])], ci = c => (order.indexOf(c) + 1) || 999;
  const gene = (g, c) => !ctState.lit ? `<span class="mkg">${esc(g)}</span>` : deg[c]?.has(g) ? `<b class="mkg mkdeg" data-tip="<b>${esc(g)}</b>: also a top gene of ${esc(c)} in this dataset">${esc(g)}</b>` : `<b class="mkg">${esc(g)}</b>`;
  const row = (r, sub) => `<div class="mkrec${sub ? " mksub" : ""}" data-mk="${esc(r.id)}"><span class="mklab">${esc(r.label)}${r.data_label && r.data_label !== r.label ? ` <span class="sub">(in the data: ${esc(r.data_label)})</span>` : ""}${r.descriptor ? ` <span class="sub">(${esc(r.descriptor)})</span>` : ""}</span>: ${r.genes.map(g => gene(g, r.cls)).join(", ")} <span class="mkloc">${esc(mkPaper(r.paper))}, ${esc(r.location)}</span></div>`;
  const cls = recs.filter(r => r.level === "class").sort((a, b) => ci(a.cls) - ci(b.cls) || a.id.localeCompare(b.id));
  const subs = recs.filter(r => r.level !== "class"), used = new Set();
  let h = "";
  cls.forEach(c => { h += row(c, false); subs.filter(s => !used.has(s.id) && s.paper === c.paper && s.cls === c.cls && (!s.parent || s.parent === c.label || cls.filter(x => x.paper === s.paper && x.cls === s.cls).length === 1)).forEach(s => { used.add(s.id); h += row(s, true); }); });
  subs.filter(s => !used.has(s.id)).sort((a, b) => ci(a.cls) - ci(b.cls) || a.id.localeCompare(b.id)).forEach(s => h += row(s, true));
  return `<div class="mklist"><h3>Markers the authors used</h3><p class="sub">As the source paper's text names them (Results and Methods). ${ctState.lit ? "Every gene is bold; <b class=\"mkg mkdeg\">green</b> genes are also among that class's top genes in this dataset." : "Highlighting is off."}</p>${h}</div>`;
}
// the genes that mark each class: DEG heatmap (default) or the dot plot, then the authors' markers
function ctGenesSection(id) {
  const t = CT[id]; if (!t || !t.genes?.length) return "";
  const v = ctState.view, tog = [["heatmap", "heatmap"], ["dots", "dot plot"]].map(([k, x]) => `<button data-ctview="${k}" class="${k === v ? "on" : ""}">${x}</button>`).join("");
  const lit = MK ? `<span class="ctseglab">Authors' markers:</span>${[["on", true], ["off", false]].map(([k, on]) => `<button data-ctlit="${k}" class="${on === ctState.lit ? "on" : ""}">${k}</button>`).join("")}` : "";
  const how = t.deg_method ? `Top genes of each class: ${esc(t.deg_method)}.` : "Genes of each class (from the project's own report).";
  const mkNote = MK && ctState.lit ? ` Bold green gene names: markers the authors used for the class the gene is grouped under.` : "";
  return `<section class="card ctgenes" data-ds="${esc(id)}"><div class="sechead"><div><h2>Genes that mark each class</h2><p>${how} Read across a row: red cells are genes higher in that class than in the others.${mkNote}</p></div><div class="ctseg">${tog}${lit ? `<span class="ctsegsep"></span>${lit}` : ""}</div></div>
    ${v === "dots" ? dotplot(id) : ctHeatmap(id)}${ctMarkerList(id)}</section>`;
}
// called by the dataset page (pages.dataset): the annotation account, then the genes section
function annotationSection(id) { return CT[id] ? ctAnnotationSection(id) + ctGenesSection(id) : ""; }
document.addEventListener("click", e => { const b = e.target.closest?.("[data-ctview],[data-ctlit]"); if (!b) return;
  if (b.dataset.ctview) ctState.view = b.dataset.ctview; else ctState.lit = b.dataset.ctlit === "on";
  const sec = b.closest("section.ctgenes"); if (!sec) return;
  const w = document.createElement("div"); w.innerHTML = ctGenesSection(sec.dataset.ds); sec.replaceWith(w.firstElementChild); });
// human claims tested in an animal dataset (and the reverse): context, outside the rating
function speciesSection(id) {
  const l = (GRPD.species_tests || []).filter(e => e.d === id); if (!l.length) return "";
  const inf = l.filter(e => e.o !== "not_testable"), n = {}; inf.forEach(e => n[e.o] = (n[e.o] || 0) + 1);
  const sp = spOfD(DS[id] || {}), other = sp === "mouse" ? "human" : "mouse";
  return `<section class="card"><h2>${other === "human" ? "Human" : "Mouse"} claims tested here, as context</h2><p class="sub">${l.length} claims made in ${other} studies were tested on this dataset's counterpart comparison; ${inf.length} could be tested. These tests are shown beside each claim and do not count in its rating.</p>
  ${outLegend(["reproduced", "direction_only", "not_reproduced", "contradicted"])}${stacked([{label: `${inf.length} informative tests`, segs: ["reproduced", "direction_only", "not_reproduced", "contradicted"].map(k => ({n: n[k] || 0, color: OUT[k][1], label: OUT[k][0]}))}], {width: 480, labelW: 130})}
  <details><summary class="sub" style="cursor:pointer">The tests (${inf.length})</summary><table><thead><tr><th>Claim</th><th>Outcome</th><th>Compared</th><th>z</th><th>Statement</th></tr></thead><tbody>${inf.sort((a, b) => OUTK.indexOf(a.o) - OUTK.indexOf(b.o)).map(e => `<tr data-href="#claim/${enc(e.c)}"><td class="sub">${esc(e.c)}</td><td>${badge(e.o)}</td><td class="sub">${esc(e.con || "")}</td><td class="num">${f2(e.z)}</td><td>${esc(C[e.c]?.statement || "")}</td></tr>`).join("")}</tbody></table></details></section>`;
}
// why a test could not run, in plain words
const noteText = n => String(n || "").replace(/^contrast 'within' with template '([^']+)' handled in a later pass$/, (m, t) => `no donor-level test for a within-sample claim of this design (${t.replace(/_/g, " ")})`)
  .replace(/^template '([^']+)' handled in a later pass$/, (m, t) => t === "not_testable" ? "judged not testable in expression data when the claim was extracted" : `no donor-level test for this kind of claim (${t.replace(/_/g, " ")})`);

