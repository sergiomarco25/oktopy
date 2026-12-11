// Runs an annotated-paper page (oktopy manuscripts) in node against stub DOM objects; any exception fails.
// usage: node manuscript_smoke.js page.html     (prints "ok" when the page drew its main column)
"use strict";
const fs = require("fs"), vm = require("vm");
const html = fs.readFileSync(process.argv[2], "utf8");
const js = html.slice(html.indexOf("<script>") + 8, html.lastIndexOf("</script>"));
const els = {};
const fake = () => { const t = {innerHTML: "", textContent: "", href: "", style: {}, dataset: {}, classList: {toggle() {}, add() {}, remove() {}}};
  return new Proxy(t, {get: (o, k) => k in o ? o[k] : typeof k === "string" ? (() => fake()) : undefined, set: (o, k, v) => { o[k] = v; return true; }}); };
const el = s => (els[s] ??= fake());
const ctx = {console, location: {hash: "", href: ""}, setTimeout: () => 0, CSS: {escape: s => s},
  document: {querySelector: el, querySelectorAll: () => [], getElementById: id => el("#" + id), addEventListener() {}, body: el("body")}};
ctx.window = ctx;
vm.createContext(ctx);
vm.runInContext(js, ctx, {filename: "manuscript.js"});
if (!el("#main").innerHTML.length) throw new Error("empty page");
console.log("ok");
