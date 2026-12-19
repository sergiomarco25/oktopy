// --- datasets
// donor metadata (oktopy.donors): what each dataset reports about its donors, per diagnosis group; never rated
const DON = D.donors || {}, DCFG = D.donor_cfg || {labels: {}, table: []};
const donLabel = c => DCFG.labels[c] || c.replace(/_/g, " ");
const donCell = x => x ? `${esc(x[0]).replace(/; /g, " · ")}${x[2] ? ` <span class="sub">(${x[2]} not reported)</span>` : ""}` : `<span class="sub">–</span>`;
function donorSection(id) {
  const rows = DON[id]; if (!rows || !rows.length) return "";
  const grp = ["all", ...new Set(rows.flatMap(r => Object.keys(r[2])).filter(g => g !== "all"))];
  return `<section class="card"><h2>Donors: what this dataset reports</h2><div class="sub">Per diagnosis group, from the dataset's own metadata; counts are donors.</div>
  <table class="dontab"><thead><tr><th></th>${grp.map(g => `<th>${g === "all" ? "All donors" : esc(g)}</th>`).join("")}</tr></thead><tbody>${rows.map(r => `<tr><td><b>${esc(donLabel(r[0]))}</b></td>${grp.map(g => `<td>${donCell(r[2][g])}</td>`).join("")}</tr>`).join("")}</tbody></table></section>`;
}
function donorTable(list) {
  const cols = DCFG.table.filter(c => list.some(d => (DON[d.dataset] || []).some(r => r[0] === c)));
  if (!cols.length) return "";
  const get = (d, c) => ((DON[d.dataset] || []).find(r => r[0] === c) || [])[2]?.all;
  return `<section class="card"><h2>Donor metadata</h2><div class="sub">What each dataset reports about all its donors; open a dataset for the numbers per diagnosis group.</div>
  <div class="tblwrap"><table class="dontab"><thead><tr><th>Dataset</th><th>Donors</th>${cols.map(c => `<th>${esc(donLabel(c))}</th>`).join("")}</tr></thead><tbody>${list.map(d => `<tr data-href="#dataset/${enc(d.dataset)}"><td>${esc(d.label || d.cohort)}</td><td>${d.n_donors}</td>${cols.map(c => `<td>${donCell(get(d, c))}</td>`).join("")}</tr>`).join("")}</tbody></table></div></section>`;
}
const dsCards = list => `<div class="grid4">${list.map(d => { const ev = (EV_D[d.dataset] || []).filter(e => e.role === "replication" && e.o !== "not_testable"); const rep = ev.filter(e => e.o === "reproduced").length;
    return `<div class="ccard" data-href="#dataset/${enc(d.dataset)}">${umapCanvas(d.dataset, 200, 150)}<div class="n">${esc(d.label || d.cohort)}</div>${GRPD.attrs?.[d.dataset]?.model ? `<div class="sub">${esc(GRPD.attrs[d.dataset].model)}</div>` : ""}<div class="sub">${esc(split(d.regions).join(", "))}</div><div class="sub">${d.n_donors} donors · ancestry ${esc(d.ancestry_basis === "not_reported" ? "not reported" : d.ancestry_basis)}</div><div class="sub">${ev.length} tests of other claims, ${pct(rep, ev.length)}% reproduced</div></div>`; }).join("")}</div>`;
pages.datasets = () => `<h1>Datasets</h1><p class="lead">The ${D.datasets.length} harmonised ${esc(F.dataset_kind || "single-nucleus")} datasets: what they sampled, who the donors are, and how the published claims fared in each.</p>
  <section class="card">${landscape()}</section>
  ${donorTable(D.datasets)}
  ${SPLIT ? SPECIES.map(sp => { const l = D.datasets.filter(d => spOfD(d) === sp); return l.length ? `<div class="spband"><h2>${spPill(sp)}${l.length} datasets</h2></div>${dsCards(l)}` : ""; }).join("") : dsCards(D.datasets)}`;
const dsState = {o: ""};
const dcf = {...CF0}; let dcfFor = "";  // the dataset page's own claim filters: they never change the Claims page's
const dsClaims = id => claimsAbout(c => c.ds === id);
function drawDsClaims() { const el = $("#dcl"); if (!el) return; const own = dsClaims(dcfFor), l = own.filter(claimFilter(dcf));
  el.innerHTML = `${l.length < own.length ? `<div class="sub">${l.length} of ${own.length} claims</div>` : ""}${claimTable(l)}`; }
pages.dataset = id => {
  const d = DS[id]; if (!d) return `<div class="empty">Unknown dataset.</div>`;
  if (dcfFor !== id) { Object.assign(dcf, CF0); dcfFor = id; }
  const own = claimsAbout(c => c.ds === id), ev = (EV_D[id] || []).filter(e => e.role === "replication"), inf = ev.filter(e => e.o !== "not_testable");
  const by = {}; split(d.donors_by_disease).forEach(x => { const m = x.match(/^(.*) (\d+)$/); if (m) by[m[1]] = +m[2]; });
  let anc = ""; try { if (d.ancestry_counts) anc = Object.entries(JSON.parse(d.ancestry_counts)).map(([k, v]) => `${k} ${v}`).join(" · "); } catch (e) {}
  const n = {}; inf.forEach(e => n[e.o] = (n[e.o] || 0) + 1);
  return `<div class="crumb"><a href="#datasets">Datasets</a> › ${esc(id)}${d.cohort_status && d.cohort_status !== "reviewed" ? ` · <span style="color:var(--crit)">cohort context: ${esc(d.cohort_status)}</span>` : ""}</div><h1>${esc(d.label || d.cohort)}</h1><div class="sub">${esc(d.title)} ${d.doi ? `<a href="https://doi.org/${esc(d.doi)}" target="_blank" rel="noopener">doi</a>` : ""}</div>
  <section class="card"><div class="two"><div><h2>Cohort</h2><dl class="kv">
    <dt>Sample</dt><dd>${esc(d.organism)} · ${esc(d.sample_type)}</dd><dt>Regions</dt><dd>${split(d.regions).map(r => SITE_OF_REGION[r] ? `<a class="chip" href="#region/${enc(SITE_OF_REGION[r])}">${esc(r)}</a>` : `<span class="chip">${esc(r)}</span>`).join("")}</dd>
    <dt>Donors</dt><dd>${d.n_donors} · ${d.n_female} F / ${d.n_male} M · age ${esc(d.age_range)} · PMI ${esc(d.pmi_range)} h</dd>
    <dt>Ancestry</dt><dd><b>${esc(d.ancestry_summary)}</b>${anc ? `<br><span class="sub">${esc(anc)}</span>` : ""}<br><span class="sub">${esc(d.ancestry_basis)} · ${esc(d.ancestry_source)}</span></dd>
    <dt>Biobank</dt><dd>${esc(d.brain_banks || "–")} ${d.country ? "· " + esc(d.country) : ""}</dd><dt>Diagnoses</dt><dd>${esc(d.disease_definitions || "–")}</dd>
    <dt>Staging</dt><dd>${esc(d.staging || "–")}</dd><dt>Sampling</dt><dd>${esc(d.sampling || "–")}</dd><dt>Assay</dt><dd>${esc(d.assay || d.modality)}</dd><dt>Accession</dt><dd>${esc(d.accession)} · ${esc(d.access)}</dd>
    ${d.cohort_notes ? `<dt>Notes</dt><dd>${esc(d.cohort_notes)}</dd>` : ""}</dl></div>
  <div><h2>Donors by diagnosis</h2>${hbars(Object.entries(by).map(([k, v]) => ({label: k, v, color: css("--accent")})), {width: 420, labelW: 90, positive: true, axis: "donors"})}
  <h2 style="margin-top:14px">Other studies' claims tested here</h2>${outLegend(["reproduced", "direction_only", "not_reproduced", "contradicted"])}${stacked([{label: `${inf.length} informative tests`, segs: ["reproduced", "direction_only", "not_reproduced", "contradicted"].map(k => ({n: n[k] || 0, color: OUT[k][1], label: OUT[k][0]}))}], {width: 480, labelW: 130})}</div></div></section>
  ${donorSection(id)}
  ${umapSection(id)}
  ${annotationSection(id)}
  ${speciesSection(id)}
  <section class="card"><h2>Claims drawn from this dataset (${own.length})</h2>${own.length ? `<div class="controls">${claimFilterBar(dcf, {p: "dcf", hide: ["ds"], claims: own})}</div>` : ""}<div id="dcl">${(() => { const l = own.filter(claimFilter(dcf)); return `${l.length < own.length ? `<div class="sub">${l.length} of ${own.length} claims</div>` : ""}${claimTable(l)}`; })()}</div></section>
  <section class="card"><div class="sechead"><h2>Tests of other claims in this dataset</h2><select onchange="dsState.o=this.value;rerender()"><option value="">All outcomes</option>${OUTK.map(o => `<option value="${o}" ${o === dsState.o ? "selected" : ""}>${OUT[o][0]}</option>`).join("")}</select></div>
  <table><thead><tr><th>Claim</th><th>Outcome</th><th>Region</th><th>z</th><th>Statement</th></tr></thead><tbody>${ev.filter(e => !dsState.o || e.o === dsState.o).sort((a, b) => OUTK.indexOf(a.o) - OUTK.indexOf(b.o)).map(e => `<tr data-href="#claim/${enc(e.c)}"><td class="sub">${esc(e.c)}</td><td>${badge(e.o)}</td><td>${esc(e.rm || "")}</td><td class="num">${f2(e.z)}</td><td>${esc(C[e.c]?.statement || "")}</td></tr>`).join("")}</tbody></table></section>`;
};
