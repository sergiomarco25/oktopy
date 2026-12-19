// --- claims explorer
const CF0 = {q: "", theme: "", cell: "", region: "", tier: "", cert: "", origin: "", ds: "", species: "", gp: "", order: "", exp: "", assay: ""};
const cf = {...CF0};
// dataset columns of the claims table, ordered and grouped by a dataset attribute: the [groups] groupings that are
// properties of a dataset (not "region", which is per test), then species, assay, region, year, ancestry, donors
const DS_ORDER = (() => { const a = {}, nr = "not reported";
  for (const [k, col] of Object.entries(GRPD.by || {})) if (col !== "region" && col !== "contrast") a[k] = d => (GRPD.attrs?.[d] || {})[k] || nr;
  if (!a.species && new Set(D.datasets.map(spOfD)).size > 1) a.species = d => spOfD(DS[d]);
  if (!a.assay && D.datasets.some(d => d.modality)) a.assay = d => DS[d]?.modality || nr;
  if (new Set(D.datasets.map(d => d.regions || "")).size > 1) a["dataset regions"] = d => split(DS[d]?.regions).join(", ") || nr;
  if (D.datasets.some(d => d.year)) a.year = d => DS[d]?.year ? String(Math.round(+DS[d].year)) : nr;
  if (D.datasets.some(d => d.ancestry_summary && !/not.reported/i.test(d.ancestry_summary))) a.ancestry = d => /not.reported/i.test(DS[d]?.ancestry_summary || "") ? nr : DS[d]?.ancestry_summary || nr;
  return a; })();
function orderCols(cols) {  // -> [columns, bands [[label, n]]]
  const k = cf.order;
  if (k === "donors") return [cols.slice().sort((a, b) => (+DS[b]?.n_donors || 0) - (+DS[a]?.n_donors || 0)), []];
  const f = DS_ORDER[k]; if (!f) return [cols, []];
  const lab = Object.fromEntries(cols.map(d => [d, f(d)])), first = {};
  cols.forEach((d, i) => { first[lab[d]] ??= i; });
  const rank = l => l === "not reported" ? 2 : l === "human" ? 0 : 1;
  const out = cols.slice().sort((a, b) => rank(lab[a]) - rank(lab[b]) || (k === "year" ? lab[a].localeCompare(lab[b]) : first[lab[a]] - first[lab[b]]) || cols.indexOf(a) - cols.indexOf(b));
  const bands = []; for (const d of out) { const l = lab[d]; if (bands.length && bands[bands.length - 1][0] === l) bands[bands.length - 1][1]++; else bands.push([l, 1]); }
  return [out, bands];
}
// [groups]: filter claims by how their groups compare ("grouping|pattern", or "grouping|differ": p between < 0.05)
const GP_OPTS = (() => { const n = {};
  for (const g of (GRPD.diff || [])) { if (g.pattern !== "one group tested") n[`${g.grouping}|${g.pattern}`] = (n[`${g.grouping}|${g.pattern}`] || 0) + 1;
    if (g.p_between != null && g.p_between < 0.05) n[`${g.grouping}|differ`] = (n[`${g.grouping}|differ`] || 0) + 1; }
  return Object.entries(n).sort((a, b) => a[0].localeCompare(b[0])); })();
const gpMatch = (c, st = cf) => { if (!st.gp) return true; const [k, pat] = st.gp.split("|"), d = GDIFF_OF[c.id]?.[k];
  return !!d && (pat === "differ" ? d.p_between != null && d.p_between < 0.05 : d.pattern === pat); };
// The claim filters, shared by the Claims page and the dataset pages: claimFilterBar(state, opts) draws the controls,
// claimFilter(state) is the predicate, bindFilterBar(state, opts, redraw) wires them. opts: p = id prefix, hide = keys
// whose control is left out (a dataset page fixes its source dataset), order = the "Datasets by" control.
function claimFilterBar(st, o = {}) {
  const p = o.p || "cf", hide = new Set(o.hide || []), list = o.claims || D.claims;
  const themes = [...new Set(list.flatMap(c => split(c.themes)))].sort();
  const opt = (vals, cur, lab) => `<option value="">${lab}</option>` + vals.map(v => `<option value="${esc(v)}" ${v === cur ? "selected" : ""}>${esc(v)}</option>`).join("");
  const exp = EXPS.length ? `<select id="${p}e"><option value="">Any evidence</option><option value="with" ${st.exp === "with" ? "selected" : ""}>With experimental validation</option><option value="without" ${st.exp === "without" ? "selected" : ""}>Without experimental validation</option></select><select id="${p}a" style="${st.exp === "with" ? "" : "display:none"}">${opt(EXP_ASSAYS, st.assay, "Any assay")}</select>` : "";
  const species = SPLIT ? `<select id="${p}s"><option value="">All species</option>${SPECIES.map(s => `<option value="${esc(s)}" ${s === st.species ? "selected" : ""}>${esc(spName(s))} claims</option>`).join("")}</select>` : "";
  const gp = GP_OPTS.length ? `<select id="${p}g"><option value="">Any group pattern</option>${GP_OPTS.map(([v, n]) => { const [k, pat] = v.split("|"); return `<option value="${esc(v)}" ${v === st.gp ? "selected" : ""}>${esc(k)}: ${esc(pat === "differ" ? "groups differ (p < 0.05)" : pat)} (${n})</option>`; }).join("")}</select>` : "";
  return `<input class="f" id="${p}q" placeholder="Search text, gene, state…" value="${esc(st.q)}" style="width:220px">
    <select id="${p}t">${opt(themes, st.theme, "All themes")}</select>
    <select id="${p}c">${opt([...new Set(list.flatMap(c => split(c.cell_types)))].sort(), st.cell, "All cell types")}</select>
    <select id="${p}r">${opt([...new Set(list.flatMap(c => split(c.region_groups)))].sort(), st.region, "All region groups")}</select>
    <select id="${p}i">${opt(VORDER.filter(v => list.some(c => (c.verdict || "Untested") === v)), st.tier, "All verdicts")}</select>
    <select id="${p}k">${opt(CORDER, st.cert, "Any certainty")}</select>${exp}
    <select id="${p}o"><option value="">Published claims and findings</option><option value="published" ${st.origin === "published" ? "selected" : ""}>Published claims only</option><option value="finding" ${st.origin === "finding" ? "selected" : ""}>This study's findings only</option></select>
    ${hide.has("ds") ? "" : `<select id="${p}d">${opt(DSORDER, st.ds, "All source datasets")}</select>`}${species}${gp}
    ${o.order ? `<label class="sub">Datasets by <select id="${p}x"><option value="">as listed</option>${[...Object.keys(DS_ORDER), "donors"].map(k => `<option value="${esc(k)}" ${k === st.order ? "selected" : ""}>${esc(k === "donors" ? "donors (most first)" : k)}</option>`).join("")}</select></label>` : ""}`;
}
function claimFilter(st) {
  const q = (st.q || "").toLowerCase();
  return c => (!q || `${c.id} ${c.statement} ${c.cell_state} ${c.genes} ${c.subject}`.toLowerCase().includes(q)) && (!st.theme || split(c.themes).includes(st.theme)) &&
    (!st.cell || split(c.cell_types).includes(st.cell)) && (!st.region || split(c.region_groups).includes(st.region)) && (!st.tier || (c.verdict || "Untested") === st.tier) && (!st.cert || c.certainty === st.cert) && (!st.origin || (c.origin || "published") === st.origin) && (!st.ds || c.ds === st.ds) &&
    (!st.species || spOfC(c).includes(st.species)) && gpMatch(c, st) &&
    (!st.exp || (st.exp === "with") === !!EXP_C[c.id]) && (!st.assay || st.exp !== "with" || (EXP_C[c.id] || []).some(x => x.assay === st.assay));
}
function bindFilterBar(st, o, redraw) {
  const p = o.p || "cf";
  const b = (id, k) => { const e = $("#" + p + id); if (e) e.addEventListener("input", () => { st[k] = e.value;
    if (k === "exp") { if (st.exp !== "with") st.assay = ""; const a = $("#" + p + "a"); if (a) { a.style.display = st.exp === "with" ? "" : "none"; if (!st.assay) a.value = ""; } }
    redraw(); }); };
  b("q", "q"); b("t", "theme"); b("c", "cell"); b("r", "region"); b("i", "tier"); b("k", "cert"); b("o", "origin"); b("d", "ds"); b("s", "species"); b("g", "gp"); b("x", "order"); b("e", "exp"); b("a", "assay");
}
pages.claims = params => {
  if (params) Object.assign(cf, params);
  return `<h1>Claims</h1><p class="lead">Every catalogued claim (rows) with its rating (verdict${glsI("verdict")} and certainty${glsI("certainty")}, ●●●● = high) and its re-test in each dataset (columns). Ranked by rating. Click a row for its full context and data; click a column header for the dataset.${EXPS.length ? " ◆ marks a claim the authors also checked with another experiment." : ""}</p>
  <section class="card"><div class="controls">${claimFilterBar(cf, {p: "cf", order: true})}</div>
    ${outLegend()}<div class="note">Outlined square: the claim's own source data.${REGION_SCOPE ? " Each claim is rated in the region(s) it names. Hatched square: a test outside the claim's scope, in a dataset without the claimed region" + (Object.keys(SPT_C).length ? " or in the other species (on the counterpart comparison; genes by one-to-one orthologue, cell states by their curated counterpart)" : "") + ". Those tests are rated apart, per other region" + (Object.keys(SPT_C).length ? " and per model" : "") + " (the tags under each rating), and never change the claim's own rating." : Object.keys(SPT_C).length ? " Hatched square: a test in the other species, on the counterpart comparison (genes by one-to-one orthologue, cell states by their curated counterpart); these tests have their own rating per model, shown under the claim's rating, and never change it." : ""}</div><div id="cmat"></div></section>`;
};
function drawMatrix() {
  const el = $("#cmat"); if (!el) return;
  const list = claimsAbout(claimFilter(cf));
  const [COLS, bands] = orderCols(SPLIT && cf.species ? DSORDER.filter(d => spOfD(DS[d]) === cf.species) : DSORDER);
  const band = bands.length ? `<div></div><div></div>${bands.map(([l, n]) => `<div class="gb" style="grid-column:span ${n}" title="${esc(cf.order)}: ${esc(l)} (${n} dataset${n === 1 ? "" : "s"})">${esc(l)}</div>`).join("")}<div></div>` : "";
  const head = `<div class="mhead" style="--nd:${COLS.length}">${band}<div class="sub" style="padding:4px 8px">${list.length} claims</div><div class="sub" style="padding:4px 8px">rating</div>${COLS.map(d => `<div class="v" data-href="#dataset/${enc(d)}">${esc(d)}</div>`).join("")}<div class="sub" style="padding:4px 8px">statement</div></div>`;
  el.innerHTML = `<div class="matrix">${head}${list.map(c => { const ev = Object.fromEntries((EV_C[c.id] || []).map(e => [e.d, e]));
    for (const e of (SPT_C[c.id] || [])) if (!ev[e.d] || (!SPT_INF(ev[e.d]) && ev[e.d].role === "other_species" && SPT_INF(e))) ev[e.d] = e;
    return `<div class="mrow" style="--nd:${COLS.length}" data-href="#claim/${enc(c.id)}"><div class="s sub">${esc(c.id)}</div><div class="s" style="font-size:11.5px">${ratingBadge(c)}${hasScope(c) ? `<div>${spMini(c)}</div>` : ""}</div>${COLS.map(d => { const e = ev[d], xsp = e && e.role === "other_species", xr = e && REGION_SCOPE && e.role !== "source" && e.rm === "other", xs = xsp || xr;
      return `<div class="mcell${xs ? " xs" : ""}" style="background-color:${e ? (OUT[e.o] || OUT.not_testable)[1] : "transparent"};${e && e.role === "source" ? "outline:2px solid var(--ink);outline-offset:-1px" : ""}"${e ? attr(tip(d, [(OUT[e.o] || [e.o])[0] + (e.role === "source" ? " · source data" : xsp ? ` · other species, on ${e.con || "the counterpart comparison"}; rated apart` : xr ? ` · other region (${e.reg || "no claimed region here"}); rated apart` : ""), e.z != null ? `z ${f2(e.z)}` : null, e.nc != null ? `${e.nc} vs ${e.nr} units` : null])) : ""}></div>`; }).join("")}<div class="s">${originBadge(c)}${expMark(c)}${esc(c.statement)}</div></div>`; }).join("")}</div>`;
}
function bindClaims() {
  bindFilterBar(cf, {p: "cf"}, drawMatrix);
  $("#cfx")?.addEventListener("input", e => { if (GRP_OPTS()[e.target.value]) testState.by = e.target.value; });  // claim pages group their tests the same way
  drawMatrix();
}
pages.claim = (id, xid) => {
  const c = C[id]; if (!c) return `<div class="empty">Unknown claim ${esc(id)}</div>`;
  const moved = xid && EXP_ID[xid]?.former_claim_id && location.hash.includes(EXP_ID[xid].former_claim_id) ? EXP_ID[xid] : null;
  const p = P[c.paper] || {}, d = DS[c.ds] || {};
  const ev = (EV_C[id] || []).slice().sort((a, b) => (a.role === "source" ? -1 : 1) - (b.role === "source" ? -1 : 1) || OUTK.indexOf(a.o) - OUTK.indexOf(b.o));
  const zo = e => Math.abs(e.z) * (["reproduced", "direction_only"].includes(e.o) ? 1 : -1);
  const tested = [...ev, ...(SPT_C[id] || [])].filter(e => e.o !== "not_testable" && e.z != null).map(e => ({...e, z: zo(e)}));
  const zmax = niceMax(Math.max(2, ...tested.map(e => Math.min(Math.abs(e.z), 12))));
  const dot = tested.map(e => ({label: `${DS[e.d]?.label || e.d}${e.role === "source" ? " (source)" : e.role === "other_species" ? " (other species)" : ""}`, est: Math.max(-zmax, Math.min(zmax, e.z)), sig: true, color: (OUT[e.o] || OUT.not_testable)[1], href: "#dataset/" + enc(e.d),
    tip: tip(e.d, [(OUT[e.o] || [e.o])[0], `z ${f2(e.z)} · effect ${f2(e.effect)} · p ${fp(e.p)}`, e.nc != null ? `${e.nc} vs ${e.nr} units` : null, e.rm ? `region: ${e.rm}` : null, esc([e.reg, e.cls].filter(Boolean).join(" · "))])}));
  const rels = D.relations.filter(r => r.a === id || (r.basis === "computed" && r.b === id));
  const withIds = (labels, ids) => split(labels).map((l, i) => `${esc(l)}<span class="oid">${esc(split(ids)[i] || "")}</span>`).join(", ");
  return `<div class="crumb"><a href="#claims">Claims</a> › ${esc(c.id)} · <a href="#graph/claim:${enc(c.id)}">in the graph</a> · ${isF(c) ? `<span class="pill">This study</span> finding · ${esc(c.analysis_date || "")}` : `${esc(p.first_author || c.paper)} ${p.year ? Math.round(p.year) : ""} · ${esc(c.centrality)}`}</div>
  ${moved ? `<div class="note xmoved">${esc(moved.former_claim_id)} is no longer a claim: it was an experiment, now ${esc(moved.id)}, shown below with the claim it checks.</div>` : ""}
  <h1 style="font-size:24px">${expMark(c)}${esc(c.statement)}</h1>
  ${c.quote ? `<blockquote>“${esc(c.quote)}” — ${esc(c.location)}${paperHref(c.paper, c.id) && !isF(c) ? ` · <a href="${paperHref(c.paper, c.id)}">read it in the paper →</a>` : ""}</blockquote>` : ""}
  ${isF(c) ? `<div class="sub">Produced by <code>${esc(c.analysis_script)}</code> from <code>${esc(c.analysis_results)}</code>; the evidence is read from that table at every build.${c.notes ? `<br>Note: ${esc(c.notes)}` : ""}</div>` :
    `<div class="sub">${esc(p.title || "")} ${p.doi ? `<a href="https://doi.org/${esc(p.doi)}" target="_blank" rel="noopener">doi:${esc(p.doi)}</a>` : ""}</div>`}
  ${ratingPanel(c)}${evidenceCard(c)}${expSection(id, xid)}${scopePanel(c)}
  ${bgBox(BG_OF_CLAIM(id), {claim: id})}
  <section class="card"><div class="two"><div><h2>Evidence across datasets</h2><p class="sub">Test statistic in each dataset where the claim could be tested: z, positive = change in the direction the paper claims. Colour = outcome.</p>
    ${tested.length ? forest(dot, {width: 560, labelW: 200, axis: "test z (positive = in the claimed direction)", max: zmax}) : `<div class="empty">Not tested${glsI("untested_categories")}${D.untested?.[id] ? `: ${esc(D.untested[id][1])}${D.untested[id][3] ? `<div class="sub">${esc(D.untested[id][0])}. What would make it testable: ${esc(D.untested[id][3])}</div>` : ""}` : " in the harmonised data."}</div>`}${outLegend()}<div>${strip(id)}</div></div>
  <div><h2>Context</h2><dl class="kv">
    <dt>Organism</dt><dd>${withIds(c.organisms, c.organism_ids)}${c.organism_note ? ` — ${esc(c.organism_note)}` : ""}</dd>
    <dt>Sample</dt><dd>${esc(c.sample_type)}</dd>
    <dt>Region</dt><dd>${withIds(c.regions, c.region_ids)}${c.region_asserted.includes("multiple") ? ` <span class="sub">(paper: multiple regions)</span>` : ""}</dd>
    <dt>Cell type</dt><dd>${split(c.cell_types).map(t => `<a href="#cell/${enc(t === "All" ? "ALL" : t)}">${t === "All" ? "" : glyph(t, 14) + " "}${esc(t)}</a>`).join(", ")}<span class="oid">${esc(c.cell_type_ids)}</span>${c.cell_state ? `<br>state: <b>${esc(c.cell_state)}</b>` : ""}</dd>
    <dt>Assay</dt><dd>${esc(c.assay)}<span class="oid">${esc(c.assay_id)}</span></dd>
    <dt>Assertion</dt><dd><b>${esc(c.subject)}</b> <span class="chip">${esc(c.predicate)}</span> ${c.case_group ? `${esc(c.case_group)} vs ${esc(c.reference_group)}` : esc(c.comparison_raw)}</dd>
    <dt>Unit / method</dt><dd>${esc(c.unit_of_analysis)} · ${esc(c.method)}</dd>
    <dt>Reported</dt><dd>${esc(c.reported_stat)}</dd>
    <dt>Source data</dt><dd>${isF(c) ? `this study's donor-level analysis of ${new Set(ev.map(e => e.d)).size} datasets` : !c.ds && D.public ? `the authors' own cohort, not part of this public release` : `<a href="#dataset/${enc(c.ds)}">${esc(c.ds)}</a> · ${esc(d.cohort || "")}<br>ancestry: <b>${esc(d.ancestry_summary || "not reported")}</b>${d.brain_banks ? `<br>${esc(d.brain_banks)}` : ""}`}</dd>
    ${c.genes ? `<dt>Genes</dt><dd>${split(c.genes).map(g => `<a class="chip" href="#gene/${enc(g)}">${esc(g)}</a>`).join("")}</dd>` : ""}
  </dl>${c.needs_review ? `<div class="note">Needs review: ${esc(c.needs_review)}</div>` : ""}</div></div></section>
  <section class="card"><h2>Contextualised statement</h2><div class="ctx">${esc(c.statement)} ${esc(c.context_text)} ${esc(c.evidence_text)}</div></section>
  ${rels.length ? `<section class="card"><h2>Related</h2>${rels.map(r => r.basis === "curated" ? `<div>${r.r.startsWith("supports") ? "Supports" : "Opposes"} <a href="#statement/${r.b}">${esc(ST[r.b]?.statement || r.b)}</a></div>` : `<div><span class="chip">${esc(r.r.replace("_", " "))}</span> <a href="#claim/${enc(r.a === id ? r.b : r.a)}">${esc(C[r.a === id ? r.b : r.a]?.statement || "")}</a></div>`).join("")}</section>` : ""}
  ${testsSection(id, ev)}`;
};
// --- all tests of a claim, grouped by a dataset attribute (species, region, assay ...), with each group's result
const GRP_OPTS = () => {  // grouping name -> (test -> group label)
  const attr = k => e => (GRPD.attrs?.[e.d] || {})[k] || "not reported";
  const reg = e => e.reg || "not reported";
  const con = k => e => { const c = e.role === "other_species" ? e.con : GRPD.ev_contrast?.[e.c]?.[e.d]; return c ? (GRPD.contrast_labels?.[k]?.[c] || c) : "not reported"; };
  if (GRPD.by) return Object.fromEntries(Object.entries(GRPD.by).map(([k, col]) => [k, col === "region" ? reg : col === "contrast" ? con(k) : attr(k)]));
  return {organism: e => DS[e.d]?.organism || "not reported", region: reg, assay: e => DS[e.d]?.modality || "not reported",
    year: e => DS[e.d]?.year ? String(Math.round(DS[e.d].year)) : "not reported"};
};
function grpSummary(g) {
  if (!g) return "";
  const call = {holds: "holds", opposite: "against the claim", "not shown": "not shown", "effect found": "an effect found (claim: none)"}[g.call] || g.call;
  return `${g.k} dataset${g.k === 1 ? "" : "s"} · <b>${esc(call)}</b> · combined z ${f2(g.z)}, p ${fp(g.p)}${g.est != null ? ` · pooled effect ${f2(g.est)} ± ${f2(g.se)}` : ""}${g.own ? ` <span class="pill">claim's species</span>` : ""}`;
}
function testsSection(id, ev) {
  const all = [...ev, ...(SPT_C[id] || [])], opts = GRP_OPTS(), by = opts[testState.by] ? testState.by : "";
  const row = e => `<tr data-href="#dataset/${enc(e.d)}"><td>${esc(e.d)}${e.v && e.v !== "both" ? ` <span class="sub">(${esc(e.v)})</span>` : ""}</td><td>${e.role === "other_species" ? `other species <span class="pill" title="tested on ${esc(e.con || "")} for the claim's ${esc(e.cc || "")}; context only, not in the rating">context</span>${glsI("context_tests")}` : esc(e.role)}</td><td>${esc(e.rm || "")}</td><td>${badge(e.o)}</td><td class="num">${f2(e.z)}</td><td class="num">${fp(e.p)}</td><td class="num">${e.nc ?? ""}${e.nr != null ? "/" + e.nr : ""}</td><td class="sub">${esc([e.reg, e.cls].filter(Boolean).join(" · ") || noteText(e.note))}</td></tr>`;
  let body;
  if (!by) body = all.map(row).join("");
  else {
    const groups = {};
    for (const e of all) (groups[opts[by](e)] ??= []).push(e);
    const sum = GRP_OF[id]?.[by] || {};
    const order = Object.keys(groups).sort((a, b) => (sum[b]?.own || 0) - (sum[a]?.own || 0) || (b === "not reported" ? -1 : 0) - (a === "not reported" ? -1 : 0) || a.localeCompare(b));
    body = order.map(k => { const l = groups[k], t = l.filter(e => e.o !== "not_testable").length;
      return `<tr class="grph"><td colspan="8"><b>${esc(k)}</b> <span class="sub">· ${sum[k] ? grpSummary(sum[k]) : `${t} of ${l.length} tested`}</span></td></tr>${l.map(row).join("")}`; }).join("");
  }
  const diffs = Object.entries(GDIFF_OF[id] || {});
  const dtext = diffs.length ? `<div class="sub" style="margin:4px 0 8px">${diffs.map(([k, d]) => `<div><b>${esc(k)}</b>: ${esc(d.pattern)}${d.p_between != null ? ` · difference between groups p ${fp(d.p_between)}${d.larger_in ? `, larger in ${esc(d.larger_in)}` : ""}` : ""}${d.few ? " · a group has fewer than 2 datasets: no difference found is not evidence of none" : ""}</div>`).join("")}</div>` : "";
  return `<section class="card"><div class="sechead"><h2>All tests</h2><div class="controls">Group by <select onchange="testState.by=this.value;rerender()"><option value="">none</option>${Object.keys(opts).map(k => `<option value="${esc(k)}" ${k === by ? "selected" : ""}>${esc(k)}</option>`).join("")}</select></div></div>
  ${dtext}${(SPT_C[id] || []).length ? `<p class="sub">Tests in the other species are context: they use the counterpart comparison and do not count in the rating.</p>` : ""}
  <table><thead><tr><th>Dataset</th><th>Role${glsI("internal_replication")}</th><th>Region</th><th>Outcome${glsI("outcome")}</th><th>z</th><th>p</th><th>n case/ref</th><th>Tested in</th></tr></thead><tbody>${body}</tbody></table></section>`;
}
// --- rating panel (oktopy.rating)
const DOMAINS = [["rob", "Risk of bias", "sorted nuclei, cell-level statistics, confounding"], ["inconsistency", "Inconsistency", "do datasets agree?"],
  ["indirectness", "Indirectness", "tested where and how the claim says?"], ["imprecision", "Imprecision", "enough donors, narrow interval?"],
  ["dependence", "Dependence", "evidence independent of the claimants?"], ["robustness", "Robustness", "do other calibrated methods reproduce it?"],
  ["upgrade", "Upgrades", "large effect, gradient, triangulation"]];
// support score ([rating] scheme = "score", rules 3.0.0): the probability the claim holds, and its leave-one-out range
function scoreBlock(c) {
  if (c.score == null || c.score === "") return "";
  const S = +c.score, lo = +c.score_loo_min, hi = +c.score_loo_max, W = 300, x = v => 6 + (W - 12) * v / 100;
  const band = (a, b, col) => `<rect x="${x(a)}" y="10" width="${x(b) - x(a)}" height="8" fill="${col}"/>`;
  const svg = `<svg width="${W}" height="40" role="img" aria-label="support score ${Math.round(S)}">${band(0, 5, "var(--crit)")}${band(5, 20, "var(--unlikely)")}${band(20, 80, "var(--untested)")}${band(80, 95, "var(--likely)")}${band(95, 100, "var(--good)")}
    ${isFinite(lo) && isFinite(hi) && hi > lo ? `<rect x="${x(lo)}" y="6" width="${Math.max(1, x(hi) - x(lo))}" height="16" fill="none" stroke="var(--ink)" stroke-dasharray="2 2"/>` : ""}
    <path d="M${x(S)} 4 l5 -4 h-10z" transform="translate(0 2)" fill="var(--ink)"/><line x1="${x(S)}" x2="${x(S)}" y1="6" y2="22" stroke="var(--ink)" stroke-width="2"/>
    ${[0, 5, 20, 80, 95, 100].map(v => `<text x="${x(v)}" y="34" font-size="9.5" text-anchor="middle" fill="var(--muted)">${v}</text>`).join("")}</svg>`;
  const what = c.family === "pattern" ? "that most datasets point the way the claim says" : c.null_claim == 1 || c.null_claim === "True" ? "that there is no meaningful difference, as the claim says" : "that the effect goes the way the claim says";
  return `<div class="scorebox"><div class="scorenum">${Math.round(S)}<small>/100</small></div><div>${svg}
  <div class="sub">Support score${glsI("support_score")}: the probability, pooling every dataset's test, ${what}. ${isFinite(lo) && hi > lo ? `Leaving out any one dataset it stays between ${Math.round(lo)} and ${Math.round(hi)}${c.score_pivot ? ` (most sensitive to ${esc(c.score_pivot)})` : ""}. ` : "One dataset only. "}${c.n_for} dataset${c.n_for == 1 ? "" : "s"} reproduce it, ${c.n_against} go${c.n_against == 1 ? "es" : ""} against it.
  Supported: ≥ 95 with at least two datasets and ≥ 80 whichever dataset is left out (detection claims: two datasets detect it); likely: ≥ 80; contradicted and likely not: the mirror. One dataset alone never decides a verdict.</div></div></div>`;
}
function scopePanel(c) {
  const rg = RGR_C[c.id] || [], sp = SPR_C[c.id] || []; if (!rg.length && !sp.length) return "";
  const one = r => `<h3>${esc(r.target)}: <span style="color:${VCOL(r.verdict)}">${esc(r.verdict)}</span>, ${esc((r.certainty || "").toLowerCase())} certainty <span class="sub" style="text-transform:none;letter-spacing:0">· ${r.k} dataset${r.k == 1 ? "" : "s"}</span></h3>${r.score != null && r.score !== "" ? scoreBlock({score: r.score, score_loo_min: r.lmin, score_loo_max: r.lmax, n_for: r.n_for, n_against: r.n_against, family: r.family, null_claim: c.null_claim}) : ""}`;
  const ext = l => l.filter(r => ["Supported", "Likely supported", "Supported (no effect)"].includes(r.verdict)).map(r => r.target);
  const reg = split(c.regions).join(", ");
  const sum = rg.length ? `<p>${ext(rg).length ? `Holds beyond ${esc(reg || "the claimed region")} in <b>${esc(ext(rg).join(", "))}</b>${ext(rg).length < rg.length ? `; not shown in ${esc(rg.filter(r => !ext(rg).includes(r.target)).map(r => r.target).join(", "))}` : ""}.` : `Not shown to extend beyond ${esc(reg || "the claimed region")} in the ${rg.length} other region${rg.length === 1 ? "" : "s"} tested.`}</p>` : "";
  const rtests = [...(RGT_C[c.id] || []).map(e => ({...e, tr: e.tr})), ...(EV_C[c.id] || []).filter(e => e.role !== "source" && e.rm === "other" && e.reg && !String(e.reg).includes(";")).map(e => ({...e, tr: e.reg}))].filter(e => e.o !== "not_testable" && e.z != null);
  const rtab = rtests.length ? `<details><summary class="sub">The ${rtests.length} tests in other regions</summary><table><thead><tr><th>Region</th><th>Dataset</th><th>Outcome</th><th>z</th><th>Units</th><th>Cells</th></tr></thead><tbody>${rtests.sort((a, b) => String(a.tr).localeCompare(String(b.tr))).map(e => `<tr data-href="#dataset/${enc(e.d)}"><td>${esc(e.tr)}</td><td>${esc(e.d)}</td><td>${badge(e.o)}</td><td class="num">${f2(e.z)}</td><td class="num">${e.nc ?? ""}${e.nr != null ? "/" + e.nr : ""}</td><td class="sub">${esc(e.cls || "")}</td></tr>`).join("")}</tbody></table></details>` : "";
  return `<section class="card"><div class="sechead"><div><h2>Beyond the claim's scope${glsI("region_scope")}</h2><p class="sub">The rating above uses only the claim's own scope${reg && REGION_SCOPE ? ` (${esc(reg)}${sp.length ? ", its own species" : ""})` : ""}. Here the claim is rated again where it was not made, each target apart, with the same rules, to see whether it is a more general finding. These ratings never change the one above.</p></div></div>
  ${rg.length ? `<h2 style="font-size:16px">In other regions</h2><p class="sub">The same comparison in each other region, one region at a time.</p>${sum}${rg.map(one).join("")}${rtab}` : ""}
  ${sp.length ? `<h2 style="font-size:16px">In the other species${glsI("context_tests")}</h2><p class="sub">The claim re-tested in the other species' datasets on the counterpart comparison (genes by one-to-one orthologue, cell states by their curated counterpart), one rating per model.</p>${sp.map(one).join("")}` : ""}</section>`;
}
// evidence card (0.8.0): the numbers behind the rating, per dataset; report only, none of it changes a verdict
const EVI = D.evid || {}, EVI_C = {};
for (const [k, rows] of Object.entries(EVI)) for (const r of (rows || [])) ((EVI_C[r.c] ??= {})[k] ??= []).push(r);
function evidenceCard(c) {
  const e = EVI_C[c.id]; if (!e) return "";
  const rt = (e.rt || []).slice().sort((a, b) => (b.w || 0) - (a.w || 0));
  const by = (k, f) => { const o = {}; for (const r of (e[k] || [])) (o[r.d] ??= []).push(f ? f(r) : r); return o; };
  const lodo = by("lodo"), down = by("down"), mv = by("mv");
  const ds = [...new Set([...rt.map(r => r.d), ...Object.keys(lodo), ...Object.keys(down), ...Object.keys(mv)])];
  if (!ds.length && !(e.meta || []).length) return "";
  const rtd = {}; for (const r of rt) rtd[r.d] = r;
  const lodoTxt = d => { const l = lodo[d]; if (!l) return "–"; const f = l.filter(r => r.fragile); return f.length ? `<b style="color:var(--crit)">fragile</b>${f[0].infl ? ` (${esc(f[0].infl)})` : ""}` : `stable (${l[0].drops} drops)`; };
  const downTxt = d => { const l = down[d]; if (!l) return "–"; const m = {}; for (const r of l) (m[r.f] ??= []).push(+r.sr); return Object.keys(m).sort((a, b) => a - b).map(f => f2(m[f].reduce((a, b) => a + b, 0) / m[f].length)).join(" / "); };
  const mvTxt = d => { const l = (mv[d] || []).filter(r => r.cal); if (!l.length) return "–"; const ok = l.filter(r => r.same); return `<span title="${esc(l.map(r => `${r.m}: ${r.om}`).join("; "))}">${ok.length} of ${l.length} agree</span>`; };
  const forestRows = rt.filter(r => r.smd != null && r.se != null).map(r => ({label: r.d, est: +r.smd, lo: +r.smd - 1.96 * r.se, hi: +r.smd + 1.96 * r.se, sig: r.o === "reproduced", note: r.w != null ? `${Math.round(100 * r.w)}%` : "", href: `#dataset/${enc(r.d)}`}));
  if (forestRows.length && c.est != null) forestRows.push({label: "pooled", est: +c.est, lo: +c.lo, hi: +c.hi, sig: true, color: css("--accent"), note: ""});
  const meta = (e.meta || []).filter(m => (m.v || "both") === "both" || !(e.meta || []).some(x => (x.v || "both") === "both"));
  return `<section class="card"><div class="sechead"><div><h2>Evidence behind the rating</h2><p class="sub">Every number that went into the rating or tested it, per dataset. Report only: the robustness columns never change the verdict (the multiverse can lower certainty where the project switches it on, as the table above says).</p></div></div>
  ${forestRows.length ? `<div style="overflow-x:auto">${forest(forestRows, {width: 760, labelW: 170, rowH: 24, axis: "standardised effect d, positive = as claimed (95% CI)", noteW: 50, band: 0.2})}</div><p class="sub">Each dataset's effect as the rating pooled it, weight on the right; the last row is the random-effects pool. Shaded: within ±0.2, a trivial effect.</p>` : ""}
  ${ds.length ? `<table><thead><tr><th>Dataset</th><th>Outcome${glsI("outcome")}</th><th>z (as claimed)</th><th>d ± SE</th><th>Weight</th><th>Flags</th><th>One donor out</th><th>Donors kept 25 / 50 / 75 %: share reproducing</th><th>Other methods</th></tr></thead><tbody>${ds.map(d => { const r = rtd[d] || {}; return `<tr data-href="#dataset/${enc(d)}"><td>${esc(d)}${r.role === "source" ? ` <span class="sub">own data</span>` : ""}</td><td>${r.o ? badge(r.o) : "–"}</td><td>${f2(r.zo)}</td><td>${r.smd != null ? `${f2(r.smd)} ± ${f2(r.se)}` : "–"}</td><td>${r.w != null ? Math.round(100 * r.w) + "%" : "–"}</td><td class="sub">${esc(r.flag || "")}</td><td>${lodoTxt(d)}</td><td>${downTxt(d)}</td><td>${mvTxt(d)}</td></tr>`; }).join("")}</tbody></table>` : ""}
  ${meta.length ? `<details><summary class="sub">The separate meta step (oktopy meta, not used by the rating)</summary><table><thead><tr><th>Scope</th><th>Datasets</th><th>Combined z</th><th>p</th><th>I²</th><th>Class</th></tr></thead><tbody>${meta.map(m => `<tr><td>${esc(m.scope)}</td><td>${m.k}</td><td>${f2(m.z)}</td><td>${m.p != null ? (+m.p).toExponential(1) : "–"}</td><td>${m.I2 != null ? Math.round(100 * m.I2) + "%" : "–"}</td><td>${esc(m.scope === "all" ? m.rob || "" : "")}</td></tr>`).join("")}</tbody></table></details>` : ""}</section>`;
}
function ratingPanel(c) {
  if (!c.verdict) return "";
  const reasons = split((c.reasons || "").replace(/; /g, ";"));
  const why = key => reasons.filter(r => r.toLowerCase().startsWith(key === "rob" ? "risk of bias" : key === "upgrade" ? "upgrade" : key)).map(r => r.replace(/^[^:]+: /, "")).join("; ");
  const eff = c.family === "effect" && c.est != null ? `pooled effect ${f2(c.est)} (95% CI ${f2(c.lo)} to ${f2(c.hi)}), approx. standardised mean difference, positive = as claimed; I² ${pct(c.i2 || 0, 1)}%` :
    c.family === "pattern" ? `detected in ${pct(c.detect || 0, 1)}% of datasets; combined z ${f2(c.z_comb)}` : "no informative test";
  return `<section class="card"><div class="sechead"><div><h2>Rating${glsI("verdict")}</h2><p>${ratingBadge(c)} <b>${esc(c.verdict)}</b>${glsI(glsVKey(c.verdict))}, ${esc((c.certainty || "").toLowerCase())} certainty${glsI("certainty")} · ${esc(eff)}</p></div></div>${scoreBlock(c)}
  <table><thead><tr><th>Domain</th><th>Effect on certainty</th><th>Reason</th></tr></thead><tbody>
  <tr><td>Starting level${glsI("starting_level")}</td><td><b>${esc(c.start || "Very low")}</b></td><td class="sub">${c.k_cohorts || 0} independent cohorts with an informative donor-level test (≥ 3 high, 2 moderate, 1 low, none very low)</td></tr>
  ${DOMAINS.filter(([k]) => k !== "robustness" || c.robustness !== undefined).map(([k, n, q]) => { const v = +c[k] || 0; return `<tr><td>${n}${GLS_DOMAIN[k] ? glsI(GLS_DOMAIN[k]) : ""}<div class="sub">${q}</div></td><td>${v === 0 ? "none" : v > 0 ? `<b style="color:var(--good)">+${v}</b>` : `<b style="color:var(--crit)">${v}</b>`}</td><td class="sub">${esc(why(k) || (v === 0 ? (k === "upgrade" ? "none applied" : "no serious concern") : ""))}</td></tr>`; }).join("")}
  <tr><td>Final certainty${glsI("certainty")}</td><td><b>${esc(c.certainty)}</b> ${certDots(c.certainty)}</td><td class="sub">Not yet assessed: ${esc(c.not_assessed || "")}</td></tr></tbody></table>
  ${c.scope_tested ? `<h3>Scope of validity${glsI("region_scope")}</h3><div class="sub">Tested in: ${esc(c.scope_tested)}<br>In the claimed direction in: ${esc(c.scope_held || "none")}${c.caveats ? `<br>Caveat: ${esc(c.caveats)}` : ""}</div>` : ""}</section>`;
}
