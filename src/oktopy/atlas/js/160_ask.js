// ------------------------------------------------------------------ ask the atlas: retrieval over every record + Claude (when hosted on claude.ai)
const DOCS = [], DOC = {};
function addDoc(id, kind, title, text, href) { const d = {id, kind, title, text, href}; DOCS.push(d); DOC[id] = d; }
(function buildDocs() {
  for (const c of D.claims) { const p = P[c.paper] || {};
    addDoc("claim:" + c.id, "claim", c.statement, `Published claim (${p.first_author || c.paper} ${p.year ? Math.round(p.year) : ""}, ${c.centrality}). ${SPLIT ? `Species: ${spOfC(c).join(" and ")}. ` : ""}${c.statement} Subject: ${c.subject}; ${c.predicate}; ${c.case_group ? c.case_group + " vs " + c.reference_group : c.comparison_raw}. Themes: ${c.themes || ""}. Reported: ${c.reported_stat || ""}. ${c.context_text} ${c.evidence_text}`, "#claim/" + enc(c.id)); }
  for (const x of EXPS) addDoc("exp:" + x.id, "experiment", x.statement, `Experiment by the authors (${x.assay}, ${x.readout}; ${x.figure}) checking ${(x.claims || []).join(", ")}: ${x.statement} Measured: ${x.targets}${x.counterstain ? ` (gated on ${x.counterstain})` : ""}. Comparison: ${x.comparison}; direction ${x.direction}; result ${(EXP_RES[x.result] || [x.result])[0].toLowerCase()}. Donors ${x.n_case ?? "?"}${x.n_ref != null ? " vs " + x.n_ref : ""}; unit of analysis ${x.unit_of_analysis}; tissue ${EXP_TISSUE[x.tissue_source] || x.tissue_source}. ${x.reported_stat || ""} Shown, not rated.`, `#claim/${enc((x.claims || [""])[0])}/${enc(x.id)}`);
  for (const b of D.background || []) addDoc("bg:" + b.id, "reference", b.statement, `Reference knowledge from ${b.evidence_type}. ${b.statement} ` + (b.references || []).map(r => `${r.citation} ${r.finding}`).join(" ") + ` Bears on statements ${(b.statements || []).join(", ") || "none"}; regions ${(b.regions || []).join(", ") || "none"}. Measurement note: ${b.measurement_note || ""}`, "#reference/" + enc(b.id));
  for (const s of D.statements) { const rs = D.relations.filter(r => r.b === s.statement_id);
    addDoc("stmt:" + s.statement_id, "consensus", s.statement, `${SPLIT ? `${spName(stmtSp(s))} consensus statement` : "Consensus statement"} (${rs.filter(r => r.r.startsWith("supports")).length} supporting, ${rs.filter(r => r.r.startsWith("opposes")).length} opposing published claims). Verdict of the cross-dataset re-analysis: ${s.verdict}. Evidence: ${s.our_evidence}`, "#statement/" + s.statement_id); }
  const byPC = {}; for (const r of D.prog) (byPC[r.programme + "|" + r.cell_class] ??= []).push(r);
  for (const [k, rows] of Object.entries(byPC)) { const [pg, c] = k.split("|"); const o = t => rows.find(r => r.test === t);
    const parts = Object.keys(TESTS).map(t => o(t) && `${TESTS[t]}: ${f2(o(t).est)} (FDR ${fp(o(t).fdr)}, ${o(t).k} datasets)`).filter(Boolean);
    addDoc("prog:" + k, "programme", `${pname(pg)} in ${cname(c)}`, `Transcriptional programme "${pname(pg)}" (${PROG[pg]?.group || ""}) scored per donor in ${cname(c)} and meta-analysed across datasets; effects are Hedges' g vs controls (correlations as Fisher z). ${parts.join("; ")}.`, `#programme/${enc(pg)}/${enc(c)}`); }
  for (const c of CELLS) { const rows = D.comp.filter(r => r.cell_class === c && r.contrast === MAIN); if (!rows.length) continue;
    addDoc("comp:" + c, "composition", `Share of ${cname(c)} in ${CASES}`, `Cell composition change for ${cname(c)}, ${esc(F.case_label || "cases vs controls")}, difference in logit share pooled across datasets: ` + rows.map(r => `${r.scope}, ${r.denominator}: ${f2(r.est)} (FDR ${fp(r.fdr)}, ${r.k} datasets, I² ${pct(r.I2, 1)}%)`).join("; ") + ".", "#cell/" + enc(c)); }
  for (const [site, p] of Object.entries(D.sites)) { const rows = D.region.filter(r => r.site === site);
    addDoc("region:" + site, "region", site, `Region ${site}${p.stage ? `, reached at stage ${p.stage}` : ""}. Case-control effects (Hedges' g): ` + rows.map(r => `${pname(r.programme)} in ${cname(r.cell_class)} ${f2(r.est)} (p ${fp(r.p)}, ${r.donors} donors)`).join("; ") + ".", "#region/" + enc(site)); }
  for (const d of D.datasets) addDoc("ds:" + d.dataset, "dataset", d.label || d.cohort, `Dataset ${d.label || d.dataset} (${d.cohort}). ${d.organism}, ${d.sample_type}; regions ${d.regions}; ${d.n_donors} donors (${d.donors_by_disease}); ${d.n_female} female, ${d.n_male} male; age ${d.age_range}. Ancestry: ${d.ancestry_summary}. Biobank: ${d.brain_banks || "not reported"}. Diagnoses: ${d.disease_definitions}. Sampling: ${d.sampling}. Assay: ${d.assay || d.modality}. Staging: ${d.staging || ""}.`, "#dataset/" + enc(d.dataset));
  const bySP = {}; for (const r of D.spec) (bySP[r.programme + "|" + r.cell_class] ??= []).push(r);
  for (const [k, rows] of Object.entries(bySP)) { const [pg, c] = k.split("|");
    addDoc("spec:" + k, "specificity", `${pname(pg)} in ${c} across disorders (PsychAD)`, `Disease specificity in PsychAD (Lee 2026, dorsolateral prefrontal cortex), each diagnosis vs 258 controls, effect in control SD: ` + rows.map(r => `${r.group} ${f2(r.effect_sd)} (FDR ${fp(r.fdr)}, n=${r.n_group})`).join("; ") + ".", "#programme/" + enc(pg)); }
  for (const c of CELLS) { const rows = D.gen.filter(g => g.cell_class === c && g.k >= 3); if (!rows.length) continue;
    addDoc("gen:" + c, "genetics", `Genetic risk in ${cname(c)}`, `Genetic risk enrichment in ${cname(c)} gene sets, combined across datasets: ` + rows.map(r => `${SETNAME(r.set_type)}: z ${f2(r.z)}, p ${fp(r.p)}, ${r.k} datasets`).join("; ") + ".", "#cell/" + enc(c)); }
})();
const STOP = new Set("a an and are as at be by does do for from has have how in is it its of on or that the this to was were what when where which who why with vs versus disease".split(" ").concat(F.stop_words || []));
const SYN = Object.assign({microglial: ["microglia"], astrocytic: ["astrocytes", "astrocyte"], oligodendrocytic: ["oligodendrocytes"],
  inflammation: ["inflammatory", "reactive", "activation"], ancestry: ["ancestry", "race", "ethnicity"], specific: ["specificity"],
  genetic: ["gwas", "risk", "heritability"], tcells: ["t", "cells"], expand: ["increase", "more", "number", "share"], increase: ["expand", "more"],
  lost: ["loss", "decrease", "depleted", "fewer", "share"], loss: ["lost", "depleted", "decrease"], die: ["loss", "depleted", "vulnerable"],
  infiltrate: ["infiltration", "infiltrating"], diverse: ["ancestry"], cohort: ["ancestry", "donor"], where: ["region"], when: ["stage"]}, F.synonyms || {});
const tok = t => (t.toLowerCase().match(/[a-z0-9]+/g) || []).map(w => w.length > 3 && w.endsWith("s") ? w.slice(0, -1) : w);
const IDX = (() => { const df = {}, docs = DOCS.map(d => { const tf = {}; const ts = tok(d.title + " " + d.title + " " + d.text); ts.forEach(w => tf[w] = (tf[w] || 0) + 1); Object.keys(tf).forEach(w => df[w] = (df[w] || 0) + 1); return {tf, len: ts.length}; });
  return {df, docs, avg: docs.reduce((a, b) => a + b.len, 0) / docs.length}; })();
function retrieve(q, k = 30, kind) {
  let qs = tok(q).filter(w => !STOP.has(w)); qs = qs.concat(...qs.map(w => SYN[w] || []));
  const N = DOCS.length, sc = [];
  IDX.docs.forEach((d, i) => { if (kind && DOCS[i].kind !== kind) return; let s = 0;
    for (const w of new Set(qs)) { const f = d.tf[w]; if (!f) continue; const idf = Math.log(1 + (N - IDX.df[w] + .5) / (IDX.df[w] + .5)); s += idf * f * 2.2 / (f + 1.2 * (.25 + .75 * d.len / IDX.avg)); }
    const tt = new Set(tok(DOCS[i].title)); let tb = 0; for (const w of new Set(qs)) if (tt.has(w)) tb += Math.log(1 + N / (IDX.df[w] || 1));
    s += 0.8 * tb;
    if (s > 0) sc.push([s * (DOCS[i].kind === "consensus" ? 1.4 : DOCS[i].kind === "claim" ? 1 : 1.15), i]); });
  return sc.sort((a, b) => b[0] - a[0]).slice(0, k).map(([s, i]) => DOCS[i]);
}
function mixedHits(q) { // keyword ranking plus a few records of the kinds the question points at
  const want = [[/\b(where|region|brain area|cortex|cerebell|amygdala|hippocamp|thalam|brainstem)/i, "region", 5], [/\b(cohort|donor|ancestr|divers|ethnic|dataset|sample|brain bank|sex)/i, "dataset", 8],
    [/\b(when|stage|early|late|progress)/i, "programme", 4], [/\b(specific|other disorder|other disease|dementia)/i, "specificity", 4], [/\b(gene|genetic|gwas|risk|heritab)/i, "genetics", 4],
    [/\b(lost|loss|expand|more|fewer|proportion|number|composition)/i, "composition", 4]];
  const out = retrieve(q, 24), seen = new Set(out.map(d => d.id));
  for (const [re, kind, n] of want) if (re.test(q)) for (const d of (retrieve(q, n, kind).length ? retrieve(q, n, kind) : DOCS.filter(x => x.kind === kind).slice(0, n))) if (!seen.has(d.id)) { seen.add(d.id); out.push(d); }
  return out.slice(0, 40);
}
// ---- question log: questions saved to the page's shared database 
const dbPromise = (window.claude && claude.use) ? claude.use("db").catch(() => null) : Promise.resolve(null);
const userPromise = (window.claude && claude.use) ? claude.use("user").catch(() => null) : Promise.resolve(null);
const QLOG = {list: null, error: "", started: false, off: false};
const QSTATUS = {answered: ["Answered from the " + NOUN, "var(--good)"], needs_analysis: ["Analysis requested", "var(--warn)"], in_analysis: ["Being analysed", "var(--warn)"],
  analysed: ["Analysed: new finding", "var(--accent)"], no_data: ["Not testable with these data", "var(--none)"]};
async function startQlog() {
  if (QLOG.started) return; QLOG.started = true;
  const db = await dbPromise; if (!db) { QLOG.off = true; refreshQlog(); return; }
  const timer = setTimeout(() => { if (QLOG.list === null) { QLOG.error = "The question log cannot be reached yet."; refreshQlog(); } }, 10000);
  db.collection("questions").orderBy("asked_at", "desc").limit(100).onSnapshot(sn => {
    if (!sn.metadata.fromCache) clearTimeout(timer);
    QLOG.list = sn.docs.map(d => ({id: d.id, ...d.data()})); QLOG.error = ""; refreshQlog();
  }, e => { clearTimeout(timer); QLOG.error = `The question log is unavailable (${e.code}).`; refreshQlog(); });
}
function qlogHtml() {
  if (QLOG.off) return D.links?.question_form ? `<div class="note">Questions to the evidence base are collected on GitHub, where they are answered and, when they need a new analysis, turned into rated findings: <a href="${esc(D.links.question_form)}" target="_blank" rel="noopener">ask a question</a>.</div>` : `<div class="note">The question log works when the atlas is opened on claude.ai.</div>`;
  if (QLOG.error) return `<div class="note">${esc(QLOG.error)}</div>`;
  if (QLOG.list === null) return `<div class="note">Loading the question log…</div>`;
  if (!QLOG.list.length) return `<div class="empty">No questions yet. Ask one above; it is saved here with its answer.</div>`;
  return QLOG.list.map(q => { const st = QSTATUS[q.status] || [q.status || "", "var(--none)"];
    return `<details class="qitem"><summary><span class="badge"><i style="background:${st[1]}"></i>${esc(st[0])}</span> <b>${esc(q.text)}</b> <span class="sub">${esc(String(q.asked_at || "").slice(0, 10))}${q.asker_label ? " · " + esc(q.asker_label) : ""}</span></summary>
      ${q.loop_note ? `<div class="ctx" style="margin:6px 0">${esc(q.loop_note)}</div>` : ""}
      ${(q.finding_ids || []).length ? `<div>Findings: ${(q.finding_ids || []).map(f => `<a class="chip" href="#claim/${enc(f)}">${esc(C[f]?.statement || f)}</a>`).join("")}</div>` : ""}
      ${q.answer ? `<div class="answer">${md(String(q.answer))}</div>` : ""}</details>`; }).join("");
}
const refreshQlog = () => { const e = $("#qlog"); if (e) e.innerHTML = qlogHtml(); };
async function saveQuestion() {
  const db = await dbPromise; if (!db || !ASK.q) return;
  try {
    const u = await userPromise; const uid = u ? await u.id().catch(() => "") : "";
    if (!ASK.docId) ASK.docId = "q-" + Date.now().toString(36) + "-" + Math.random().toString(36).slice(2, 6);
    await db.doc("questions/" + ASK.docId).set({text: ASK.q, asked_at: new Date().toISOString(), asker: uid || "", answer: (ASK.answer || "").slice(0, 30000),
      mode: ASK.ai ? "claude" : "search", records: [...new Set([...ASK.used, ...ASK.hits.slice(0, 12).map(d => d.id)])].slice(0, 40),
      status: "answered", analysis_requested: false, finding_ids: [], loop_note: ""});
    ASK.saved = true;
  } catch (e) { ASK.saveError = e.code || "error"; }
  refreshAsk();
}
async function requestAnalysis() {
  const db = await dbPromise; if (!db || !ASK.docId) return;
  try { await db.doc("questions/" + ASK.docId).update({status: "needs_analysis", analysis_requested: true}); ASK.requested = true; }
  catch (e) { ASK.saveError = e.code || "error"; }
  refreshAsk();
}
const ASK = {q: "", answer: "", status: "", busy: false, ctl: null, used: [], hits: [], ai: undefined};
const samplePromise = (window.claude && claude.use) ? claude.use("sample").catch(() => null) : Promise.resolve(null);
samplePromise.then(s => { ASK.ai = s; document.querySelectorAll(".askmode").forEach(e => e.innerHTML = askModeText()); });
const askModeText = () => ASK.ai ? `Answers by Claude, grounded in the ${NOUN} records and citing them.` : ASK.ai === null ? (D.public ? `Showing the most relevant records.${D.links?.question_form ? ` For a question they do not answer, use the <a href="${esc(D.links.question_form)}" target="_blank" rel="noopener">question form</a>.` : ""}` : "Showing the most relevant records. Open this " + NOUN + " on claude.ai to get written answers from Claude, grounded in these records.") : "Checking whether AI answers are available…";
const EXAMPLES = (F.examples && F.examples.length) ? F.examples : ["Which claims hold up best across datasets?", "What happens to microglia?", "Which claims were contradicted when re-tested?", "How diverse are the donor cohorts behind these conclusions?"];
const CITE = /\[((?:claim|stmt|prog|comp|region|ds|spec|gen|bg):[^\]\n]{1,140})\]/g;
function md(t) {
  let h = esc(t).replace(/\*\*(.+?)\*\*/g, "<b>$1</b>").replace(/^### (.*)$/gm, "<h4>$1</h4>").replace(/^## (.*)$/gm, "<h4>$1</h4>");
  h = h.replace(/(^|\n)((?:[-*] .*(?:\n|$))+)/g, (m, a, list) => `${a}<ul>${list.trim().split("\n").map(l => `<li>${l.replace(/^[-*] /, "")}</li>`).join("")}</ul>`);
  h = h.replace(/\[((?:claim|stmt|prog|comp|region|ds|spec|gen|bg):[^\]\n]{1,140})\]/g, (m, id) => { const raw = id.replace(/&amp;/g, "&").replace(/&#39;/g, "'").replace(/&quot;/g, '"'); const d = DOC[raw];
    return d ? `<a class="cite" href="${esc(d.href)}"${attr(tip(d.title, [esc(d.kind)]))}>${esc(raw.split(":")[0] === "claim" ? raw.slice(6) : d.title.slice(0, 40))}</a>` : `<span class="cite">${id}</span>`; });
  return h.split(/\n{2,}/).map(p => /^<(ul|h4)/.test(p) ? p : `<p>${p.replace(/\n/g, "<br>")}</p>`).join("");
}
function askBox(full) {
  return `<section class="card askcard" id="ask"><div class="sechead"><div>${full ? "" : `<h2>Ask the ${esc(NOUN)}</h2>`}<p class="askmode">${askModeText()}</p></div></div>
  <form id="askf" class="askrow"><input id="askq" placeholder="${esc(F.ask_placeholder || "Ask a question, e.g. what happens to oligodendrocytes?")}" value="${esc(ASK.q)}" autocomplete="off"><button type="submit" id="askb">${ASK.busy ? "Working…" : "Ask"}</button>${ASK.busy ? `<button type="button" id="asks">Stop</button>` : ""}</form>
  <div class="examples">${EXAMPLES.map(e => `<button type="button" class="ex" data-q="${esc(e)}">${esc(e)}</button>`).join("")}</div>
  <div id="askout">${askOut(full)}</div></section>`;
}
function askOut(full) {
  if (!ASK.q) return "";
  const hits = ASK.hits.slice(0, full ? 20 : 8);
  const used = [...new Set(ASK.used)].map(id => DOC[id]).filter(Boolean);
  const logLine = ASK.busy ? "" : ASK.saveError ? `<div class="note">The question could not be saved to the log (${esc(ASK.saveError)}).</div>` :
    ASK.saved ? `<div class="row" style="margin:6px 0"><span class="sub">Saved to the question log.</span> ${ASK.requested ? `<span class="badge"><i style="background:var(--warn)"></i>Analysis requested</span> <span class="sub">It will be run on the harmonised datasets and added as a rated finding.</span>` :
      `<button type="button" id="askreq" class="ex">The ${esc(NOUN)} cannot answer this: request an analysis</button>`}</div>` : "";
  return `${ASK.status ? `<div class="note">${esc(ASK.status)}</div>` : ""}${ASK.answer ? `<div class="answer">${md(ASK.answer)}</div>` : ""}${logLine}
  ${used.length ? `<h3>Records Claude opened</h3><div>${used.map(d => `<a class="chip" href="${esc(d.href)}">${esc(d.kind)} · ${esc(d.title.slice(0, 60))}</a>`).join("")}</div>` : ""}
  <h3>Most relevant records</h3><div class="hits">${hits.map(d => `<div class="hit" data-href="${esc(d.href)}"><span class="pill">${esc(d.kind)}</span> <b>${esc(d.title)}</b><div class="sub">${esc(d.text.slice(0, 220))}…</div></div>`).join("") || `<div class="empty">No matching records.</div>`}</div>
  ${!full ? `<div class="note"><a href="#ask">Open the full answer page →</a></div>` : ""}`;
}
const refreshAsk = () => { const o = $("#askout"); if (o) o.innerHTML = askOut(location.hash.startsWith("#ask")); const b = $("#askb"); if (b) b.textContent = ASK.busy ? "Working…" : "Ask"; };
const recordText = d => `[${d.id}] (${d.kind}) ${d.title}\n${d.text}`;
async function runAsk(q) {
  q = q.trim(); if (!q || ASK.busy) return;
  ASK.ctl?.abort(); Object.assign(ASK, {q, answer: "", used: [], hits: mixedHits(q), status: "", docId: null, saved: false, requested: false, saveError: ""});
  if (ASK.ai === undefined) ASK.ai = await samplePromise;
  if (!ASK.ai) { ASK.status = ""; rerender(); saveQuestion(); return; }
  ASK.busy = true; ASK.status = "Thinking… (the first answer can take up to a minute)"; rerender();
  const ctx = ASK.hits.map(d => recordText({...d, text: d.text.slice(0, 900)})).join("\n\n");
  const prompt = `You answer questions about ${F.scope || "single-nucleus studies of human tissue"}, using ONLY the records of an evidence atlas. The atlas holds: published claims from ${D.stats.papers} studies, each re-tested in ${D.stats.datasets} harmonised datasets (outcome per dataset and a rating)${D.statements.length ? "; consensus statements with verdicts" : ""}${D.prog.length ? "; cross-dataset meta-analyses of transcriptional programmes per cell type, of cell composition and of regions" : ""}${D.spec.length ? "; disease specificity" : ""}${D.gen.length ? "; genetic risk" : ""}; and dataset/cohort descriptions.

Rules:
- Base every statement on the records; cite them inline with their id in square brackets exactly as given, e.g. [claim:${(D.claims[0] || {}).id || "paper2024-C01"}].
- Distinguish what a paper claimed from what the cross-dataset re-analysis found (outcomes, ratings, effect sizes with FDR), and from reference knowledge established by other kinds of evidence (records [bg:...]), which takes precedence on questions the single-cell data measure poorly.
- Give numbers (effect sizes, FDR, number of datasets) where they help.${D.prog.length ? " Effects: Hedges' g for programmes, difference in logit share for composition." : ""}
- Mention relevant limits: human post-mortem tissue, mostly unreported or European ancestry, regions sampled, cell-level vs donor-level statistics.
- If the records do not answer the question, say so plainly. Use the search_atlas tool if the records below miss something.
- Answer in at most 250 words, with a one-sentence direct answer first, then short bullets. Plain Markdown, no tables.

Question: ${q}

Records:
${ctx}`;
  const tools = [
    {name: "search_atlas", description: "Search the atlas records by keywords. Returns up to 12 records (id, kind, title, text). kind optionally restricts to one of: claim, consensus, reference, programme, composition, region, dataset, specificity, genetics.",
      inputSchema: {type: "object", properties: {query: {type: "string"}, kind: {type: "string"}}, required: ["query"]},
      execute: (i) => { ASK.status = `Searching the atlas for “${String(i.query)}”…`; refreshAsk(); const r = retrieve(String(i.query || ""), 12, i.kind ? String(i.kind) : undefined); r.forEach(d => ASK.used.push(d.id)); return r.map(d => recordText({...d, text: d.text.slice(0, 700)})).join("\n\n") || "No records."; }},
    {name: "get_record", description: `Get the full text of one atlas record by its id (e.g. claim:${(D.claims[0] || {}).id}, ds:${(D.datasets[0] || {}).dataset}).`,
      inputSchema: {type: "object", properties: {id: {type: "string"}}, required: ["id"]},
      execute: (i) => { const d = DOC[String(i.id)]; if (!d) throw new Error("no record with that id"); ASK.used.push(d.id); return recordText({...d, text: d.text.slice(0, 3000)}); }}];
  let canTools = false; try { canTools = !!(await ASK.ai.limits())?.tools; } catch (e) {}
  ASK.ctl = new AbortController();
  try {
    await ASK.ai(prompt, {signal: ASK.ctl.signal, modelTier: "default", ...(canTools ? {tools} : {}), onText: ({text}) => { ASK.answer = text; ASK.status = ""; refreshAsk(); }});
    ASK.status = "";
  } catch (e) {
    ASK.answer = e.text || ASK.answer;
    ASK.status = {cancelled: "Stopped.", not_granted: "Claude is not allowed for this page; showing the most relevant records.", sampling_disabled: "Claude is not available for this account.",
      rate_limited: "Too many questions for now; try again in a little while.", refused: "Claude declined to answer this question.", prompt_too_large: "The question pulled in too much material; try a narrower question."}[e.code] || "The answer was interrupted; try again.";
    if (["not_granted", "sampling_disabled", "not_declared", "capability_disabled"].includes(e.code)) ASK.ai = null;
  } finally { ASK.busy = false; rerender(); saveQuestion(); }
}
document.addEventListener("submit", e => { if (e.target.id === "askf") { e.preventDefault(); runAsk($("#askq").value); } });
document.addEventListener("click", e => { if (e.target.id === "askreq") { requestAnalysis(); return; } const x = e.target.closest(".ex"); if (x && x.dataset.q) { $("#askq").value = x.dataset.q; runAsk(x.dataset.q); } if (e.target.id === "asks") ASK.ctl?.abort(); });
pages.ask = () => `<div class="pgwide"><h1>Ask the ${esc(NOUN)}</h1><p class="lead">Ask in plain words. Questions are answered from the ${esc(NOUN)}'s ${DOCS.length.toLocaleString()} records: published claims and how they replicated, consensus statements, cross-dataset effects per programme, cell type and brain region, disease specificity, genetics and cohorts. ${D.public ? "Questions the records do not answer can be sent to the maintainers; one that needs a new analysis is run on the harmonised datasets and comes back as a rated finding." : "Every question is kept in the log below; one the " + NOUN + " cannot answer can be sent for analysis, and its result comes back as a rated finding."}</p></div><div class="pgwide">${askBox(true)}</div>
  <section class="card"><h2>${D.public ? "Questions" : "Question log"}</h2>${D.public ? "" : `<p class="sub">Questions asked here, newest first, with their answers and what came of them.</p>`}<div id="qlog">${qlogHtml()}</div></section>`;

