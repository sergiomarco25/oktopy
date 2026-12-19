// ------------------------------------------------------------------ router, tooltip, search
let current = "";
function rerender() { route(true); }
function route(keepScroll) {
  const raw = location.hash.slice(1) || "home";
  const [path, qs] = raw.split("?"); let parts = path.split("/").map(decodeURIComponent);
  if (parts[0] === "claim" && !C[parts[1]] && EXP_FORMER[parts[1]]) { const x = EXP_FORMER[parts[1]]; parts = ["claim", x.claims[0], x.id]; }
  const params = qs ? Object.fromEntries(new URLSearchParams(qs)) : null;
  const view = parts[0], nav = {reference: "overview", cell: "cells", programme: "programmes", region: "regions", statement: "consensus", claim: "claims", dataset: "datasets", gene: "genes", graph3d: "graph", paper: "papers"}[view] || view;
  document.querySelectorAll("#nav a").forEach(a => a.classList.toggle("on", a.dataset.v === nav));
  const fn = pages[view] || pages.home;
  const y = window.scrollY;
  $("#main").innerHTML = view === "overview" ? pages.overview() : view === "summary" ? pages.summary() : view === "home" ? pages.home() : fn(parts[1] ?? params, parts[2]);
  drawUmaps();
  if (view === "claims") bindClaims();
  if (view === "dataset") bindFilterBar(dcf, {p: "dcf"}, drawDsClaims);
  const toExp = view === "claim" && parts[2] && document.getElementById("exp-" + parts[2]);
  if (view === "paper" && parts[2]) setTimeout(() => msFocus(parts[2], true), 80);
  if (view === "ask") startQlog();
  if (view === "graph3d") show3d(parts[1]); else hide3d();
  if (keepScroll === true) window.scrollTo(0, y);
  else if (toExp) setTimeout(() => document.getElementById("exp-" + parts[2])?.scrollIntoView?.({behavior: "smooth", block: "start"}), 60);
  else if ((view === "overview" || view === "summary") && parts[1]) document.getElementById(parts[1])?.scrollIntoView?.({behavior: "smooth"});
  else window.scrollTo(0, 0);
  current = raw;
}
window.addEventListener("hashchange", () => route());
document.addEventListener("click", e => { const t = e.target.closest("[data-href]"); if (t && !e.target.closest("a[href],select,input")) { location.hash = t.getAttribute("data-href").replace(/^#/, ""); } });
const tipEl = $("#tip");
document.addEventListener("mousemove", e => { const t = e.target.closest?.("[data-tip]"); if (!t) { tipEl.style.display = "none"; return; }
  tipEl.innerHTML = t.getAttribute("data-tip"); tipEl.style.display = "block";
  const w = tipEl.offsetWidth, h = tipEl.offsetHeight; let x = e.clientX + 14, y = e.clientY + 14;
  if (x + w > innerWidth - 8) x = e.clientX - w - 14; if (y + h > innerHeight - 8) y = e.clientY - h - 14; tipEl.style.left = x + "px"; tipEl.style.top = y + "px"; });
const sres = $("#sres"), qin = $("#q");
qin.addEventListener("input", () => {
  const q = qin.value.trim(), ql = q.toLowerCase(); if (q.length < 2) { sres.style.display = "none"; return; }
  const out = [];
  CELLS.filter(c => cname(c).toLowerCase().includes(ql)).forEach(c => out.push([`#cell/${enc(c)}`, cname(c), "cell type"]));
  Object.keys(PROG).filter(p => pname(p).toLowerCase().includes(ql)).forEach(p => out.push([`#programme/${enc(p)}`, pname(p), "programme"]));
  Object.keys(D.sites).filter(s => s.includes(ql)).forEach(s => out.push([`#region/${enc(s)}`, s, "brain region"]));
  D.datasets.filter(d => `${d.dataset} ${d.cohort}`.toLowerCase().includes(ql)).forEach(d => out.push([`#dataset/${enc(d.dataset)}`, d.cohort, "dataset"]));
  const G = q.toUpperCase(); Object.keys(D.gene_claims).filter(g => g === G).concat([...new Set(D.genes.map(x => x.gene))].filter(g => g.startsWith(G) && g !== G).slice(0, 5)).forEach(g => out.push([`#gene/${enc(g)}`, g, "gene"]));
  D.claims.filter(c => `${c.id} ${c.statement}`.toLowerCase().includes(ql)).slice(0, 12).forEach(c => out.push([`#claim/${enc(c.id)}`, c.statement, c.id]));
  sres.innerHTML = out.slice(0, 30).map(([h, t, k]) => `<div data-go="${esc(h)}">${esc(t)}<small>${esc(k)}</small></div>`).join("") || `<div class="sub">No matches</div>`;
  sres.style.display = "block";
});
sres.addEventListener("click", e => { const t = e.target.closest("[data-go]"); if (t) { location.hash = t.dataset.go; sres.style.display = "none"; qin.value = ""; } });
document.addEventListener("click", e => { if (!e.target.closest(".search")) sres.style.display = "none"; });
matchMedia("(prefers-color-scheme: dark)").addEventListener?.("change", () => rerender());
function drawNav() {
  const papersHref = !D.manuscripts && D.papers_href ? D.papers_href : null;
  document.getElementById("nav").innerHTML = NAV.filter(n => !n.off).sort((a, b) => a.o - b.o)
    .map(n => `<a data-v="${esc(n.v)}" href="${esc(n.v === "papers" && papersHref ? papersHref : n.href || "#" + n.v)}">${esc(n.label)}</a>`).join("");
}
drawNav();
route();
