import { loadModel } from "./model.js";
import { STRINGS, pickLanguage, makeT } from "./i18n.js";
import { PcaMap, Karyogram, shareBar, stripPlot, compositionRows, css } from "./charts.js";

const $ = (s) => document.querySelector(s);
const SOURCE_VARS = ["--s1", "--s2", "--s3", "--s4", "--s5", "--s6", "--s7", "--s8"];
// ancient sources whg, ehg, anatolia_n, iran_chg, baikal: palette slots chosen with the validator for this order
const ANC_VARS = ["--s1", "--s2", "--s7", "--s6", "--s5"];
const ANC_INK = { light: ["#fff", "#fff", "#fff", "#1e1712", "#fff"], dark: ["#fff", "#1e1712", "#fff", "#1e1712", "#fff"] };
// label ink inside a filled segment, chosen by the fill's luminance (light: gold and olive take dark ink)
const LABEL_INK = { light: ["#fff", "#fff", "#fff", "#1e1712", "#fff", "#1e1712", "#fff", "#fff"],
  dark: ["#fff", "#1e1712", "#1e1712", "#1e1712", "#fff", "#1e1712", "#fff", "#fff"] };

const app = { lang: pickLanguage(), model: null, result: null, view: null, axes: [0, 1], zoom: "all", highlight: null, compare: null, ancient: "all" };
let t = makeT(app.lang);
let map;

function store(key, value) { try { localStorage.setItem(key, value); } catch { /* ignore */ } }
function stored(key) { try { return localStorage.getItem(key); } catch { return null; } }

function themeMode() {
  const forced = document.documentElement.dataset.theme;
  if (forced) return forced;
  return matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light";
}

function pct(v, digits = 1) {
  return new Intl.NumberFormat(app.lang, { style: "percent", minimumFractionDigits: digits, maximumFractionDigits: digits }).format(v);
}
function num(v, digits = 2) {
  return new Intl.NumberFormat(app.lang, { minimumFractionDigits: digits, maximumFractionDigits: digits }).format(v);
}
function int(v) { return new Intl.NumberFormat(app.lang).format(v); }
// Russian puts a space before the percent sign, English does not
const pctSign = () => (app.lang === "ru" ? " %" : "%");

const popMeta = () => Object.fromEntries(app.model.meta.populations.map((p) => [p.id, p]));
const popLabel = (id) => popMeta()[id]?.[app.lang] ?? id;
const regionLabel = (r) => app.model.meta.regions[r]?.[app.lang === "ru" ? 0 : 1] ?? r;

// ---------------------------------------------------------------- text

function applyText() {
  document.documentElement.lang = app.lang;
  for (const node of document.querySelectorAll("[data-t]")) {
    const v = t(node.dataset.t);
    if (typeof v === "string") node.textContent = v;
  }
  for (const b of document.querySelectorAll("[data-lang]")) b.setAttribute("aria-pressed", String(b.dataset.lang === app.lang));
  if (app.model) {
    const m = app.model.meta;
    $("#lead").textContent = t("lead", { people: int(m.n_people), pops: int(m.populations.length) });
    const method = $("#method");
    method.replaceChildren();
    for (const para of STRINGS[app.lang].method) {
      const p = document.createElement("p");
      p.textContent = para.replace("{aadr}", `AADR ${m.aadr}`).replace("{people}", int(m.n_people))
        .replace("{pops}", int(m.populations.length)).replace("{snps}", int(m.n_snps)).replace("{cap}", "20");
      method.append(p);
    }
  }
  if (app.result) renderResults();
}

// ---------------------------------------------------------------- upload

function setSteps(active) {
  const order = ["read", "match", "project", "components", "ancient", "painting"];
  const list = $("#steps");
  list.hidden = false;
  list.replaceChildren(...order.map((s) => {
    const li = document.createElement("li");
    li.textContent = t(`step_${s}`);
    const i = order.indexOf(s), a = order.indexOf(active);
    li.className = i < a ? "done" : i === a ? "active" : "";
    return li;
  }));
}

function showError(key, vars) {
  $("#steps").hidden = true;
  const s = $("#status");
  s.textContent = t(key, vars);
  s.className = "status error";
}

let worker;
function analyzeFile(file) {
  if (!file || !app.model) return;
  $("#status").textContent = "";
  $("#status").className = "status";
  setSteps("read");
  worker ??= new Worker(new URL("./worker.js", import.meta.url), { type: "module" });
  worker.onmessage = (e) => {
    const d = e.data;
    if (d.step) setSteps(d.step);
    else if (d.error) showError(d.error === "few" ? "err_few" : d.error === "build38" ? "err_build38" : "err_parse", { n: int(d.n || 0) });
    else if (d.result) {
      $("#steps").hidden = true;
      app.result = d.result;
      chooseDefaults();
      $("#intro").hidden = true;
      $("#results").hidden = false;
      renderResults();
      window.scrollTo({ top: 0 });
    }
  };
  file.arrayBuffer().then((buffer) => worker.postMessage({ buffer }, [buffer]));
}

function chooseDefaults() {
  const r = app.result;
  const nearestWorld = r.views.world.nearest[0].pop;
  const region = popMeta()[nearestWorld].region;
  const showOf = (v) => new Set(app.model.meta.views[v].populations.map((p) => popMeta()[p].region));
  app.view = showOf("north_eurasia").has(region) && ["e_europe", "n_europe", "volga_ural", "c_asia", "siberia"].includes(region)
    ? "north_eurasia" : showOf("west_eurasia").has(region) ? "west_eurasia" : "world";
  app.highlight = popMeta()[r.views[app.view].nearest[0].pop].region;
  app.zoom = "all";
  app.axes = [0, 1];
  const q = r.components.q, names = Object.keys(app.model.meta.sources);
  const east = q[names.indexOf("siberia")] + q[names.indexOf("e_asia")];
  const order = q.map((v, i) => [v, i]).sort((a, b) => b[0] - a[0]);
  app.compare = east >= 0.01 && order[0][1] !== names.indexOf("e_asia") && order[0][1] !== names.indexOf("siberia")
    ? "east" : String(order[1][1]);
}

// ---------------------------------------------------------------- results

function renderResults() {
  const r = app.result, m = app.model.meta;
  // tiles
  const tiles = $("#tiles");
  const nearest = r.views[app.view].nearest[0];
  const q = r.components.q;
  const top = q.indexOf(Math.max(...q));
  const srcNames = Object.keys(m.sources);
  const tile = (label, value, note) => {
    const d = document.createElement("div");
    d.className = "tile";
    const a = document.createElement("p"); a.className = "tile-label"; a.textContent = label;
    const b = document.createElement("p"); b.className = "tile-value"; b.textContent = value;
    const c = document.createElement("p"); c.className = "tile-note"; c.textContent = note;
    d.append(a, b, c);
    return d;
  };
  tiles.replaceChildren(
    tile(t("tileSnps"), int(r.stats.called), t("tileSnpsNote", { matched: int(m.n_snps) })),
    tile(t("tileNearest"), popLabel(nearest.pop), t("tileNearestNote", { view: m.views[app.view][app.lang] })),
    tile(t("tileTop"), `${m.sources[srcNames[top]][app.lang]} · ${pct(q[top], 0)}`, t("rangeOf", ci(q[top], r.components.se[top]))),
  );
  $("#overlap-warning").hidden = r.stats.called >= 20000;

  // view tabs
  const tabs = $("#view-tabs");
  tabs.replaceChildren(...Object.keys(m.views).map((v) => {
    const b = document.createElement("button");
    b.type = "button";
    b.setAttribute("role", "tab");
    b.setAttribute("aria-selected", String(v === app.view));
    b.textContent = m.views[v][app.lang];
    b.onclick = () => { app.view = v; const reg = viewRegions(); if (!reg.includes(app.highlight)) app.highlight = popMeta()[r.views[v].nearest[0].pop].region; renderResults(); };
    return b;
  }));
  $("#axes").value = app.axes.join(",");
  const anc = m.ancient;
  const ancSel = $("#ancient");
  ancSel.replaceChildren(...[["none", t("ancientNone")], ["all", t("ancientAll")],
    ...Object.entries(anc.periods).map(([k, v]) => [k, v[app.lang === "ru" ? 0 : 1]])].map(([v, label]) => {
    const o = document.createElement("option"); o.value = v; o.textContent = label; return o;
  }));
  ancSel.value = app.ancient;
  $("#ancient-caption").hidden = app.ancient === "none";
  renderPeriods();
  for (const b of document.querySelectorAll("[data-zoom]")) b.setAttribute("aria-pressed", String(b.dataset.zoom === app.zoom));

  // region chips
  const chips = $("#region-chips");
  chips.replaceChildren(...viewRegions().map((reg) => {
    const b = document.createElement("button");
    b.type = "button";
    b.className = "chip";
    b.setAttribute("aria-pressed", String(reg === app.highlight));
    b.textContent = regionLabel(reg);
    b.onclick = () => { app.highlight = reg; renderResults(); };
    return b;
  }));

  drawMap();
  renderNearest();
  renderShares();
  renderCompare();
  renderAncient();
  renderPainting();
  renderNeanderthal();
  renderScores();
  renderPgx();
  renderTraits();
}

let pgxDef = null, pgxShown = false;
function pgxLabel(id, ph) {
  if (id === "SLCO1B1") return t(`px_slco_${ph}`);
  if (id === "CYP3A5") return t(`px_cyp3a5_${ph}`);
  if (id === "UGT1A1" && ph !== "normal") return t(`px_ugt_${ph}`);
  return t(`px_${ph}`);
}
function renderPgx() {
  const res = app.result.pgx;
  $("#pgx-card").hidden = !res || !pgxDef;
  if (!res || !pgxDef) return;
  $("#pgx-optin").hidden = pgxShown;
  $("#pgx-body").hidden = !pgxShown;
  const byId = Object.fromEntries(pgxDef.genes.map((g) => [g.id, g]));
  $("#pgx-genes").replaceChildren(...res.map((r) => {
    const d = byId[r.id];
    const el = document.createElement("article"); el.className = "trait";
    const h = document.createElement("h3"); h.textContent = r.id;
    const v = document.createElement("p"); v.className = "verdict";
    const missing = r.calls.filter((c) => c.count === null).map((c) => `${c.label} (${c.rs})`);
    v.textContent = r.phenotype ? pgxLabel(r.id, r.phenotype) : t("pxNotDetermined", { missing: missing.join(", ") });
    const g = document.createElement("p"); g.className = "geno";
    r.calls.forEach((c, i) => {
      if (i) g.append(" · ");
      g.append(`${c.label} ${c.rs} `);
      const b = document.createElement("b"); b.textContent = c.genotype || t("pxMissing"); g.append(b);
    });
    const n = document.createElement("p"); n.className = "tnote";
    n.textContent = d[app.lang].what + (r.note === "noStar13" ? ` ${t("pxNoStar13")}.` : "");
    el.append(h, v, g, n);
    return el;
  }));
}

let karyo;
function round100(x) { return Math.round(x / 100) * 100; }
function renderPainting() {
  const r = app.result.painting, P = app.model.meta.paint;
  $("#paint-card").hidden = !r || !P;
  if (!r || !P) return;
  // simulations: the pulse-model time comes out 1.3–2 times too old (typically 1.5)
  const gy = P.gen_years, BIAS = 1.5, BIAS_LO = 2, BIAS_HI = 1.3;
  const lens = r.segments.map((q) => q.cM);
  const mean = lens.length ? lens.reduce((a, b) => a + b, 0) / lens.length : 0;
  const tile = (label, value, note) => {
    const d = document.createElement("div"); d.className = "tile";
    const a = document.createElement("p"); a.className = "tile-label"; a.textContent = label;
    const b = document.createElement("p"); b.className = "tile-value"; b.textContent = value;
    const c = document.createElement("p"); c.className = "tile-note"; c.textContent = note;
    d.append(a, b, c); return d;
  };
  $("#paint-tiles").replaceChildren(
    tile(t("paTileShare"), pct(r.alpha, 0), t("paTileShareNote")),
    tile(t("paTilePieces"), int(r.segments.length), t("paTilePiecesNote", { mean: num(mean, 1), max: num(Math.max(0, ...lens), 1) })),
    tile(t("paTileTime"), t("paTileTimeValue", { years: int(round100(r.t * gy / BIAS)) }), t("paTileTimeNote", { lo: int(round100(r.tLo * gy / BIAS_LO)), hi: int(round100(r.tHi * gy / BIAS_HI)) })),
  );
  const m = app.model;
  karyo ??= new Karyogram($("#karyo"), $("#karyo-tip"));
  karyo.set({
    start: m.paint.chromStart, pos: m.arrays.snp_pos, copies: r.copies, segments: r.segments,
    label: (c, bp, seg) => `${t("paTip", { c, mb: num(bp / 1e6, 1) })}${seg ? ` · ${t("paTipSeg", { cm: num(seg.cM, 1) })}` : ""}`,
    note: (v) => t("paTipNote", { v: num(v, 2) }),
  });
  $("#karyo").setAttribute("aria-label", `${t("paTitle")}: ${int(r.segments.length)} · ${pct(r.alpha, 0)}`);
  const order = ["Lithuanian", "French", "Russian", "Mordovian", "FIN", "Karelian", "Tatar_Mishar", "Tatar_Kazan", "Chuvash", "Udmurt", "Bashkir", "Kazakh"];
  const rows = [{ label: t("you"), alpha: r.alpha, t: r.t, you: true },
    ...order.filter((p) => P.validation[p]).map((p) => ({ label: popLabel(p), alpha: P.validation[p].alpha, t: P.validation[p].t }))];
  $("#paint-table tbody").replaceChildren(...rows.map((x) => {
    const tr = document.createElement("tr"); if (x.you) tr.className = "you";
    const a = document.createElement("td"); a.textContent = x.label;
    const b = document.createElement("td"); b.className = "num"; b.textContent = pct(x.alpha, 0);
    const c = document.createElement("td"); c.className = "num"; c.textContent = int(round100(x.t * gy / BIAS));
    tr.append(a, b, c); return tr;
  }));
}

let neaDef = null;
function renderNeanderthal() {
  const r = app.result.neanderthal;
  $("#nea-card").hidden = !r || !neaDef;
  if (!r || !neaDef) return;
  const tile = (label, value, note) => {
    const d = document.createElement("div"); d.className = "tile";
    const a = document.createElement("p"); a.className = "tile-label"; a.textContent = label;
    const b = document.createElement("p"); b.className = "tile-value"; b.textContent = value;
    const c = document.createElement("p"); c.className = "tile-note"; c.textContent = note;
    d.append(a, b, c); return d;
  };
  const p100 = Math.min(99, Math.max(1, Math.round(100 * r.pct)));
  $("#nea-tiles").replaceChildren(
    tile(t("neTileShare"), `${num(r.percent, 1)}${pctSign()}`, t("neTileShareNote", { lo: num(r.percentLo, 1), hi: num(r.percentHi, 1) })),
    tile(t("neTileRel"), `× ${num(r.relative, 2)}`, app.lang === "ru" ? t("neTileRelNote", { pct: p100 }) : t("neTileRelNote", { pct: ordinalEn(p100) })),
    tile(t("neTileSites"), int(r.copies), t("neTileSitesNote", { sites: int(r.sites) })),
  );
  const scale = neaDef.median_percent / r.median;
  const rows = Object.entries(neaDef.europeans).map(([pop, v]) => ({ label: popLabel(pop), values: v.map((x) => x * scale / 100) }));
  stripPlot($("#nea-strip"), rows, r.percent / 100, { color: css("--s1"), fmt: (v) => `${num(100 * v, 2)}${pctSign()}`, youLabel: t("you"), axisFmt: (v) => `${num(100 * v, 1)}${pctSign()}`, minMax: 0.01 });
  const box = $("#nea-known");
  box.replaceChildren(...neaDef.known.map((k) => {
    const res = r.known.find((x) => x.id === k.id), L = k[app.lang];
    const el = document.createElement("article"); el.className = "trait";
    const h = document.createElement("h3"); h.textContent = L.title;
    const v = document.createElement("p"); v.className = "verdict";
    v.textContent = res.count === null ? t("traitNoData") : res.count > 0 ? L.has.replace("{n}", res.count) : L.no;
    const g = document.createElement("p"); g.className = "geno";
    g.textContent = t("neTag", { rsid: k.rsid, g: res.genotype || "—", lead: k.lead, r2: num(k.r2, 2) });
    const n = document.createElement("p"); n.className = "tnote"; n.textContent = L.note;
    el.append(h, v, g, n);
    return el;
  }));
}

let scoreDefs = [];
let healthShown = false;
// "van der Harst P" -> "van der Harst"; long consortium names -> their initials
function shortAuthor(a) {
  const name = a.replace(/\s+[A-Z]{1,3}$/, "");
  return name.length > 24 ? name.split(/\s+/).filter((w) => /^[A-Z]/.test(w)).map((w) => w[0]).join("") : name;
}
function erfApprox(x) {
  const t1 = 1 / (1 + 0.3275911 * Math.abs(x));
  const y = 1 - ((((1.061405429 * t1 - 1.453152027) * t1 + 1.421413741) * t1 - 0.284496736) * t1 + 0.254829592) * t1 * Math.exp(-x * x);
  return x >= 0 ? y : -y;
}
function ordinalEn(n) { const s = ["th", "st", "nd", "rd"], v = n % 100; return n + (s[(v - 20) % 10] || s[v] || s[0]); }
function renderScores() {
  const res = app.result.scores;
  $("#scores-card").hidden = !res || !scoreDefs.length;
  if (!res || !scoreDefs.length) return;
  const row = (d) => {
    const r = res[d.id];
    if (!r) return null;
    const pct = Math.min(99, Math.max(1, Math.round(100 * r.eur.pct)));
    // 90 % interval for another draw of variants of the same size: z ± 1.645 (a bootstrap over SNPs gives the same)
    const Phi = (z) => 0.5 * (1 + erfApprox(z / Math.SQRT2));
    const lo = Phi(r.eur.z - 1.645), hi = Phi(r.eur.z + 1.645);
    const band = lo > 0.8 ? 4 : lo > 0.5 ? 3 : hi < 0.2 ? 0 : hi < 0.5 ? 1 : 2;
    const el = document.createElement("div"); el.className = "prow";
    const st = d.study;
    el.title = t("scTip", { trait: st.trait, author: st.author, year: st.date.slice(0, 4), pmid: st.pmid, n: int(st.n) });
    const name = document.createElement("div"); name.className = "pname"; name.textContent = d[app.lang];
    const sub = document.createElement("span"); sub.className = r.used < 15 ? "psub few" : "psub";
    sub.textContent = r.used < 15 ? `${t("scSnps", { used: int(r.used), total: int(d.hits_in_study), study: `${shortAuthor(st.author)} ${st.date.slice(0, 4)}` })} · ${t("scFew")}`
      : t("scSnps", { used: int(r.used), total: int(d.hits_in_study), study: `${shortAuthor(st.author)} ${st.date.slice(0, 4)}` });
    name.append(sub);
    const track = document.createElement("div"); track.className = "ptrack"; track.setAttribute("role", "img");
    track.setAttribute("aria-label", `${d[app.lang]}: ${pct}`);
    const b = document.createElement("span"); b.className = "band";
    const m = document.createElement("span"); m.className = "mid";
    const ci = document.createElement("span"); ci.className = "ci";
    ci.style.left = `${100 * lo}%`; ci.style.width = `${Math.max(0.5, 100 * (hi - lo))}%`;
    const dot = document.createElement("span"); dot.className = "dot"; dot.style.left = `${pct}%`;
    track.append(b, m, ci, dot);
    const v = document.createElement("div"); v.className = "pverdict";
    const word = document.createElement("b"); word.textContent = STRINGS[app.lang][`sc_${d.scale}`][band];
    const fin = Math.round(100 * r.fin.pct);
    const n = document.createElement("span");
    const range = t("scRange", { lo: Math.round(100 * lo), hi: Math.round(100 * hi) });
    n.textContent = `${app.lang === "ru" ? t("scPct", { n: pct }) : `${ordinalEn(pct)} percentile`} · ${range} · ${app.lang === "ru" ? t("scFin", { n: fin }) : `among Finns ${ordinalEn(fin)}`}`;
    v.append(word, n);
    el.append(name, track, v);
    return el;
  };
  $("#scores-body").replaceChildren(...scoreDefs.filter((d) => d.category !== "health").map(row).filter(Boolean));
  $("#scores-health").replaceChildren(...scoreDefs.filter((d) => d.category === "health").map(row).filter(Boolean));
  $("#scores-health").hidden = !healthShown;
  $("#health-axis").hidden = !healthShown;
  $("#health-optin").hidden = healthShown;
}

let traitDefs = [];
function renderTraits() {
  const res = app.result.traits;
  $("#traits-card").hidden = !res || !traitDefs.length;
  if (!res || !traitDefs.length) return;
  const byId = Object.fromEntries(traitDefs.map((d) => [d.id, d]));
  $("#traits").replaceChildren(...res.map((r) => {
    const d = byId[r.id], L = d[app.lang];
    const box = document.createElement("article"); box.className = "trait";
    const h = document.createElement("h3"); h.textContent = L.title;
    const v = document.createElement("p"); v.className = "verdict"; v.textContent = r.key === null ? t("traitNoData") : L.calls[r.key];
    const g = document.createElement("p"); g.className = "geno";
    r.calls.forEach((c, i) => {
      if (i) g.append(" · ");
      g.append(`${c.rsid} `);
      const b = document.createElement("b"); b.textContent = c.genotype || "—"; g.append(b);
    });
    const f = document.createElement("p"); f.className = "freq";
    const s0 = d.snps[0];
    f.textContent = t("traitFreq", { snp: `${s0.rsid} ${s0.allele}`, allele: L.allele,
      list: ["CEU", "FIN", "EAS", "AFR"].map((k) => `${t(`freq${k}`)} ${pct(s0.freq[k], 0)}`).join(", ") });
    const n = document.createElement("p"); n.className = "tnote"; n.textContent = L.note;
    box.append(h, v, g, f, n);
    return box;
  }));
}

function renderAncient() {
  const r = app.result, A = app.model.meta.ancient_sources;
  $("#ancient-card").hidden = !r.ancient || !A;
  if (!r.ancient || !A) return;
  const names = A.order, { q, se } = r.ancient;
  const colors = ANC_VARS.map(css);
  const labels = names.map((s) => A.sources[s][app.lang]);
  shareBar($("#anc-share"), q, { colors, labelInk: ANC_INK[themeMode()], labels, fmt: (v) => pct(v, 0) });
  $("#anc-share").setAttribute("aria-label", labels.map((l, i) => `${l} ${pct(q[i])}`).join(", "));
  $("#anc-legend").replaceChildren(...names.map((s, i) => {
    const li = document.createElement("li");
    const sw = document.createElement("span"); sw.className = "sw"; sw.style.background = colors[i];
    const name = document.createElement("span"); name.className = "name"; name.textContent = labels[i];
    const val = document.createElement("span"); val.className = "val"; val.textContent = pct(q[i]);
    const c = document.createElement("span"); c.className = "ci"; c.textContent = `(${t("rangeOf", ci(q[i], se[i]))})`;
    val.append(c);
    li.append(sw, name, val);
    return li;
  }));
  // population medians from per-person estimates, then the closest ones and a few far ones for scale
  const m = app.model, S = names.length, popIds = m.meta.populations.map((p) => p.id);
  const per = {};
  for (let i = 0; i < m.arrays.ref_pop.length; i++) {
    const id = popIds[m.arrays.ref_pop[i]];
    if (!A.computed_for.includes(id)) continue;
    (per[id] ??= []).push(Array.from(m.arrays.ref_Qanc.subarray(i * S, i * S + S), (x) => x / 10000));
  }
  const med = Object.fromEntries(Object.entries(per).map(([id, rows]) => [id, names.map((_, k) => median(rows.map((x) => x[k])))]));
  const dist = (a) => Math.sqrt(a.reduce((s, v, k) => s + (v - q[k]) ** 2, 0));
  const sorted = Object.keys(med).sort((a, b) => dist(med[a]) - dist(med[b]));
  const pick = [...sorted.slice(0, 8), ...sorted.slice(-3)];
  const rows = [{ label: t("you"), values: q, you: true }, ...pick.map((id) => ({ label: popLabel(id), values: med[id] }))];
  compositionRows($("#anc-rows"), rows, { colors, labels, fmt: (v) => pct(v) });
  $("#anc-rows").setAttribute("aria-label", rows.map((r) => `${r.label}: ${r.values.map((v, k) => `${labels[k]} ${pct(v)}`).join(", ")}`).join("; "));
}

function viewRegions() {
  const regs = new Set(app.model.meta.views[app.view].populations.map((p) => popMeta()[p].region));
  return Object.keys(app.model.meta.regions).filter((r) => regs.has(r));
}

function drawMap() {
  const m = app.model, v = m.views[app.view], meta = m.meta.views[app.view];
  const res = app.result.views[app.view];
  const pops = m.meta.populations;
  const pop = Array.from(v.show, (i) => pops[m.arrays.ref_pop[i]].id);
  const region = Object.fromEntries(pops.map((p) => [p.id, p.region]));
  const counts = {};
  for (const p of pop) counts[p] = (counts[p] || 0) + 1;
  const [ax, ay] = app.axes;
  const sd = (k) => Math.sqrt(res.cov[k * m.K + k]);
  $("#map").setAttribute("aria-label", `${t("mapTitle")}: ${meta[app.lang]}. ${t("nearestTitle")}: ${res.nearest.slice(0, 3).map((n) => popLabel(n.pop)).join(", ")}`);
  map.set({
    coords: v.coords, K: m.K, n: v.show.length, pop, region, pops: meta.populations, centroids: meta.centroids,
    axes: app.axes, zoom: app.zoom, highlight: app.highlight,
    user: { t: res.t, cov: res.cov }, near: res.nearest.map((n) => n.pop),
    label: popLabel, regionLabel, countLabel: (p) => t("people", { n: int(counts[p]) }),
    axisLabel: (k) => `PC${k + 1} · ${pct(meta.explained[k], 2)}`,
    anc: ancientState(meta),
    youLabel: t("you"), youNote: `PC${ax + 1} ${num(res.t[ax])} ± ${num(1.96 * sd(ax))} · PC${ay + 1} ${num(res.t[ay])} ± ${num(1.96 * sd(ay))}`,
  });
}

function ancientState(viewMeta) {
  if (app.ancient === "none") return null;
  const m = app.model, A = m.meta.ancient;
  const byId = Object.fromEntries(A.groups.map((g) => [g.id, g]));
  const show = (gid) => byId[gid] && (app.ancient === "all" || byId[gid].period === app.ancient);
  const years = (bp) => t("yearsAgo", { n: int(Math.round((bp + (new Date().getFullYear() - 1950)) / 50) * 50) });
  return {
    n: m.arrays.anc_group.length, coords: m.views[app.view].ancCoords, group: m.arrays.anc_group, groupIds: A.order,
    show, centroids: viewMeta.anc_centroids,
    labelGroups: app.ancient === "all" ? [] : A.groups.filter((g) => g.period === app.ancient).map((g) => g.id),
    label: (gid) => byId[gid][app.lang],
    color: (gid) => css(`--p-${byId[gid].period}`),
    note: (gid) => t("ancientNote", { period: A.periods[byId[gid].period][app.lang === "ru" ? 0 : 1], date: years(byId[gid].date_bp), n: int(byId[gid].n) }),
  };
}

function renderPeriods() {
  const list = $("#periods");
  list.hidden = app.ancient === "none";
  const P = app.model.meta.ancient.periods;
  list.replaceChildren(...Object.keys(P).filter((k) => app.ancient === "all" || app.ancient === k).map((k) => {
    const li = document.createElement("li");
    const d = document.createElement("span"); d.className = "dia"; d.style.background = css(`--p-${k}`);
    const label = document.createElement("span"); label.textContent = P[k][app.lang === "ru" ? 0 : 1];
    li.append(d, label);
    return li;
  }));
}

function typicality(x) {
  return x < 0.5 ? "core" : x < 0.9 ? "inside" : x < 0.99 ? "edge" : "out";
}

function renderNearest() {
  const res = app.result.views[app.view];
  const body = $("#nearest tbody");
  body.replaceChildren(...res.nearest.slice(0, 10).map((n, i) => {
    const tr = document.createElement("tr");
    const c0 = document.createElement("td"); c0.textContent = String(i + 1);
    const c1 = document.createElement("td");
    const name = document.createElement("span"); name.className = "pop"; name.textContent = popLabel(n.pop);
    const reg = document.createElement("span"); reg.className = "region"; reg.textContent = regionLabel(popMeta()[n.pop].region);
    c1.append(name, reg);
    const c2 = document.createElement("td"); c2.className = "num"; c2.textContent = num(n.d, 1);
    const c3 = document.createElement("td");
    const w = document.createElement("span");
    const kind = typicality(n.typical);
    w.className = `where ${kind}`;
    w.textContent = t(`typ_${kind}`);
    c3.append(w);
    tr.append(c0, c1, c2, c3);
    return tr;
  }));
  const top = res.nearest[0];
  const val = app.model.meta.views[app.view].validation[top.pop];
  $("#validation-note").textContent = t("validationNote", { pop: popLabel(top.pop), own: pct(val.own, 0), region: pct(val.region, 0) });
}

// "80–93 %": the percent sign only once
function ci(q, se) {
  const f = new Intl.NumberFormat(app.lang, { style: "percent", maximumFractionDigits: 0 });
  const lo = f.formatToParts(Math.max(0, q - 1.96 * se)).filter((p) => !["percentSign", "literal"].includes(p.type)).map((p) => p.value).join("");
  return { lo, hi: f.format(Math.min(1, q + 1.96 * se)) };
}

function renderShares() {
  const m = app.model.meta, { q, se } = app.result.components;
  const names = Object.keys(m.sources);
  const colors = SOURCE_VARS.map(css);
  shareBar($("#share"), q, { colors, labelInk: LABEL_INK[themeMode()], labels: names.map((s) => m.sources[s][app.lang]), fmt: (v) => pct(v, 0) });
  $("#share").setAttribute("aria-label", names.map((s, i) => `${m.sources[s][app.lang]} ${pct(q[i])}`).join(", "));
  const legend = $("#legend");
  legend.replaceChildren(...names.map((s, i) => {
    const li = document.createElement("li");
    if (q[i] < 0.005) li.className = "zero";
    const sw = document.createElement("span"); sw.className = "sw"; sw.style.background = colors[i];
    const name = document.createElement("span"); name.className = "name"; name.textContent = m.sources[s][app.lang];
    const src = document.createElement("span"); src.className = "src";
    src.textContent = m.sources[s].pops.map(popLabel).join(", ");
    name.append(src);
    const val = document.createElement("span"); val.className = "val"; val.textContent = q[i] < 0.005 ? `< ${pct(0.005)}` : pct(q[i]);
    const c = document.createElement("span"); c.className = "ci"; c.textContent = `(${t("rangeOf", ci(q[i], se[i]))})`;
    val.append(c);
    li.append(sw, name, val);
    return li;
  }));
}

function renderCompare() {
  const m = app.model, meta = m.meta, names = Object.keys(meta.sources);
  const sel = $("#compare-component");
  const options = [["east", t("eastEurasia")], ...names.map((s, i) => [String(i), meta.sources[s][app.lang]])];
  sel.replaceChildren(...options.map(([v, label]) => { const o = document.createElement("option"); o.value = v; o.textContent = label; return o; }));
  sel.value = app.compare;
  const value = (Qrow) => app.compare === "east" ? Qrow[names.indexOf("siberia")] + Qrow[names.indexOf("e_asia")] : Qrow[+app.compare];
  const S = names.length;
  const nearest = app.result.views[app.view].nearest.slice(0, 8).map((n) => n.pop);
  const regionPops = meta.views[app.view].populations.filter((p) => popMeta()[p].region === app.highlight);
  const rowsPops = [...new Set([...nearest, ...regionPops])].slice(0, 18);
  const byPop = {};
  const popIds = meta.populations.map((p) => p.id);
  for (let i = 0; i < m.arrays.ref_pop.length; i++) {
    const id = popIds[m.arrays.ref_pop[i]];
    if (!rowsPops.includes(id)) continue;
    const row = Array.from(m.arrays.ref_Q.subarray(i * S, i * S + S), (x) => x / 10000);
    (byPop[id] ??= []).push(value(row));
  }
  const rows = rowsPops.map((p) => ({ label: popLabel(p), values: byPop[p] || [] }));
  rows.sort((a, b) => median(a.values) - median(b.values));
  const color = app.compare === "east" ? css("--s5") : css(SOURCE_VARS[+app.compare]);
  stripPlot($("#strip"), rows, value(app.result.components.q), { color, fmt: (v) => pct(v), youLabel: t("you"), axisFmt: (v) => pct(v, 0) });
}

function median(a) { const s = a.slice().sort((x, y) => x - y); return s.length ? s[Math.floor(s.length / 2)] : 0; }

// ---------------------------------------------------------------- wiring

function init() {
  const theme = stored("lineage-theme") || "auto";
  if (theme !== "auto") document.documentElement.dataset.theme = theme;
  $("#theme").value = theme;
  $("#theme").onchange = (e) => {
    const v = e.target.value;
    if (v === "auto") delete document.documentElement.dataset.theme; else document.documentElement.dataset.theme = v;
    store("lineage-theme", v);
    if (app.result) renderResults();
  };
  matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => { if (app.result) renderResults(); });
  for (const b of document.querySelectorAll("[data-lang]")) {
    b.onclick = () => { app.lang = b.dataset.lang; t = makeT(app.lang); store("lineage-lang", app.lang); applyText(); };
  }
  map = new PcaMap($("#map"), $("#tooltip"));
  $("#axes").onchange = (e) => { app.axes = e.target.value.split(",").map(Number); drawMap(); };
  $("#ancient").onchange = (e) => { app.ancient = e.target.value; $("#ancient-caption").hidden = app.ancient === "none"; renderPeriods(); drawMap(); };
  for (const b of document.querySelectorAll("[data-zoom]")) b.onclick = () => { app.zoom = b.dataset.zoom; renderResults(); };
  $("#compare-component").onchange = (e) => { app.compare = e.target.value; renderCompare(); };
  $("#file").onchange = (e) => analyzeFile(e.target.files[0]);
  const drop = $("#drop");
  for (const ev of ["dragenter", "dragover"]) drop.addEventListener(ev, (e) => { e.preventDefault(); drop.classList.add("drag"); });
  for (const ev of ["dragleave", "drop"]) drop.addEventListener(ev, (e) => { e.preventDefault(); drop.classList.remove("drag"); });
  drop.addEventListener("drop", (e) => analyzeFile(e.dataTransfer.files[0]));
  window.addEventListener("dragover", (e) => e.preventDefault());
  window.addEventListener("drop", (e) => e.preventDefault());
  $("#again").onclick = () => {
    app.result = null;
    healthShown = false;
    pgxShown = false;
    $("#results").hidden = true;
    $("#intro").hidden = false;
    $("#file").value = "";
    window.scrollTo({ top: 0 });
  };
  $("#save").onclick = () => {
    const blob = new Blob([JSON.stringify({ model: `Lineage / AADR ${app.model.meta.aadr}`, ...app.result }, null, 1)], { type: "application/json" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = "lineage-results.json";
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  };
  applyText();
  $("#status").textContent = t("loadingModel");
  fetch("model/pgx.json").then((r) => (r.ok ? r.json() : null)).then((d) => { pgxDef = d; }).catch(() => {});
  $("#pgx-show").onclick = () => { pgxShown = true; renderPgx(); };
  fetch("model/neanderthal.json").then((r) => (r.ok ? r.json() : null)).then((d) => { neaDef = d; }).catch(() => {});
  fetch("model/scores.json").then((r) => (r.ok ? r.json() : { traits: [] })).then((d) => { scoreDefs = d.traits; }).catch(() => {});
  $("#health-show").onclick = () => { healthShown = true; renderScores(); };
  fetch("model/traits.json").then((r) => (r.ok ? r.json() : [])).then((d) => { traitDefs = d; }).catch(() => {});
  loadModel("model").then((model) => {
    app.model = model;
    $("#status").textContent = "";
    applyText();
  }).catch(() => showError("modelError"));
}

init();
