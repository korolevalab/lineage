// Charts: the PCA map (canvas, thousands of points), the stacked share bar and the
// population strip plot (SVG). Colours come from CSS custom properties so both themes
// and the theme toggle work without code changes.

const SVG = "http://www.w3.org/2000/svg";

export function css(name) {
  return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
}

function el(tag, attrs = {}, parent) {
  const e = document.createElementNS(SVG, tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  if (parent) parent.appendChild(e);
  return e;
}

const measure = document.createElement("canvas").getContext("2d");
function fitText(text, width, font) {
  measure.font = font;
  if (measure.measureText(text).width <= width) return text;
  let s = text;
  while (s.length > 1 && measure.measureText(`${s}…`).width > width) s = s.slice(0, -1);
  return `${s.trimEnd()}…`;
}

function quantile(sorted, q) {
  if (!sorted.length) return 0;
  const i = (sorted.length - 1) * q, lo = Math.floor(i), hi = Math.ceil(i);
  return sorted[lo] + (sorted[hi] - sorted[lo]) * (i - lo);
}

// ---------------------------------------------------------------- PCA map

export class PcaMap {
  constructor(canvas, tooltip, { onHover } = {}) {
    this.canvas = canvas;
    this.tooltip = tooltip;
    this.onHover = onHover;
    this.state = null;
    this.hoverPop = null;
    new ResizeObserver(() => this.draw()).observe(canvas.parentElement);
    canvas.addEventListener("pointermove", (e) => this.move(e));
    canvas.addEventListener("pointerleave", () => { this.hoverPop = null; this.hoverAnc = null; this.tooltip.hidden = true; this.draw(); });
  }

  set(state) { this.state = state; this.draw(); }

  frame() {
    const s = this.state;
    const [ax, ay] = s.axes;
    const K = s.K;
    const xs = [], ys = [];
    for (let i = 0; i < s.n; i++) { xs.push(s.coords[i * K + ax]); ys.push(s.coords[i * K + ay]); }
    let x0, x1, y0, y1;
    if (s.zoom === "near" && s.user) {
      const pts = s.near.map((p) => s.centroids[p]).concat([s.user.t]);
      x0 = Math.min(...pts.map((c) => c[ax])); x1 = Math.max(...pts.map((c) => c[ax]));
      y0 = Math.min(...pts.map((c) => c[ay])); y1 = Math.max(...pts.map((c) => c[ay]));
      const sx = Math.sqrt(s.user.cov[ax * K + ax]) * 3, sy = Math.sqrt(s.user.cov[ay * K + ay]) * 3;
      x0 = Math.min(x0, s.user.t[ax] - sx); x1 = Math.max(x1, s.user.t[ax] + sx);
      y0 = Math.min(y0, s.user.t[ay] - sy); y1 = Math.max(y1, s.user.t[ay] + sy);
      const px = (x1 - x0) * 0.35 || 0.01, py = (y1 - y0) * 0.35 || 0.01;
      x0 -= px; x1 += px; y0 -= py; y1 += py;
    } else {
      const ax2 = xs.slice(), ay2 = ys.slice();
      if (s.anc) {
        for (let i = 0; i < s.anc.n; i++) {
          if (!s.anc.show(s.anc.groupIds[s.anc.group[i]])) continue;
          ax2.push(s.anc.coords[i * K + ax]); ay2.push(s.anc.coords[i * K + ay]);
        }
      }
      const sx = ax2.sort((a, b) => a - b), sy = ay2.sort((a, b) => a - b);
      x0 = quantile(sx, 0.002); x1 = quantile(sx, 0.998); y0 = quantile(sy, 0.002); y1 = quantile(sy, 0.998);
      if (s.user) {
        x0 = Math.min(x0, s.user.t[ax]); x1 = Math.max(x1, s.user.t[ax]);
        y0 = Math.min(y0, s.user.t[ay]); y1 = Math.max(y1, s.user.t[ay]);
      }
      const px = (x1 - x0) * 0.06, py = (y1 - y0) * 0.06;
      x0 -= px; x1 += px; y0 -= py; y1 += py;
    }
    return { x0, x1, y0, y1, xs, ys };
  }

  draw() {
    const s = this.state;
    if (!s) return;
    const box = this.canvas.parentElement.getBoundingClientRect();
    const W = Math.max(280, box.width);
    const H = Math.round(Math.min(680, Math.max(340, W * 0.68)));
    const dpr = window.devicePixelRatio || 1;
    this.canvas.width = Math.round(W * dpr);
    this.canvas.height = Math.round(H * dpr);
    this.canvas.style.width = `${W}px`;
    this.canvas.style.height = `${H}px`;
    const ctx = this.canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    const pad = { l: 34, r: 14, t: 14, b: 34 };
    const f = this.frame();
    const sx = (v) => pad.l + ((v - f.x0) / (f.x1 - f.x0)) * (W - pad.l - pad.r);
    const sy = (v) => H - pad.b - ((v - f.y0) / (f.y1 - f.y0)) * (H - pad.t - pad.b);
    this.scale = { sx, sy, xs: f.xs, ys: f.ys, W, H };
    const col = {
      surface: css("--surface"), ink: css("--ink"), ink2: css("--ink-2"), muted: css("--muted"),
      hair: css("--hairline"), axis: css("--rule"), point: css("--point"), accent: css("--highlight"),
      gold: css("--gold"), anc: css("--s1"),
    };
    ctx.clearRect(0, 0, W, H);
    // frame
    ctx.strokeStyle = col.hair;
    ctx.lineWidth = 1;
    ctx.strokeRect(pad.l + 0.5, pad.t + 0.5, W - pad.l - pad.r - 1, H - pad.t - pad.b - 1);
    ctx.save();
    ctx.beginPath();
    ctx.rect(pad.l, pad.t, W - pad.l - pad.r, H - pad.t - pad.b);
    ctx.clip();
    const r = s.zoom === "near" ? 3.2 : 2.4;
    const K = s.K;
    const layers = [[], [], []];
    for (let i = 0; i < s.n; i++) {
      const pop = s.pop[i];
      const layer = pop === this.hoverPop ? 2 : s.region[pop] === s.highlight ? 1 : 0;
      layers[layer].push(i);
    }
    const paint = (list, fill, alpha) => {
      ctx.globalAlpha = alpha;
      ctx.fillStyle = fill;
      for (const i of list) {
        ctx.beginPath();
        ctx.arc(sx(f.xs[i]), sy(f.ys[i]), r, 0, Math.PI * 2);
        ctx.fill();
      }
      ctx.globalAlpha = 1;
    };
    paint(layers[0], col.point, 0.55);
    paint(layers[1], col.accent, 0.85);
    paint(layers[2], col.ink, 0.95);

    // ancient people: diamonds
    const anc = s.anc;
    if (anc) {
      const [ax0, ay0] = s.axes;
      ctx.lineWidth = 1;
      ctx.strokeStyle = col.surface;
      for (let i = 0; i < anc.n; i++) {
        const gid = anc.groupIds[anc.group[i]];
        if (!anc.show(gid)) continue;
        const x = sx(anc.coords[i * K + ax0]), y = sy(anc.coords[i * K + ay0]);
        const d = gid === this.hoverAnc ? 5.5 : 4;
        ctx.globalAlpha = gid === this.hoverAnc ? 1 : 0.85;
        ctx.fillStyle = gid === this.hoverAnc ? col.ink : anc.color(gid);
        ctx.beginPath();
        ctx.moveTo(x, y - d); ctx.lineTo(x + d, y); ctx.lineTo(x, y + d); ctx.lineTo(x - d, y); ctx.closePath();
        ctx.fill(); ctx.stroke();
      }
      ctx.globalAlpha = 1;
    }

    // labels at population centroids
    const [ax, ay] = s.axes;
    const want = [...new Set([...(this.hoverPop ? [this.hoverPop] : []), ...s.near.slice(0, 6),
      ...s.pops.filter((p) => s.region[p] === s.highlight)])];
    const ancWant = s.anc ? [...new Set([...(this.hoverAnc ? [this.hoverAnc] : []), ...s.anc.labelGroups])] : [];
    const placed = [];
    if (s.user) {
      const ux = sx(s.user.t[ax]), uy = sy(s.user.t[ay]);
      placed.push({ x0: ux - 12, x1: ux + 40, y0: uy - 14, y1: uy + 12 });
    }
    ctx.font = `500 12px ${css("--font-ui")}`;
    ctx.textBaseline = "middle";
    const items = [...ancWant.map((g) => ({ g, c: s.anc.centroids[g], text: s.anc.label(g) })),
      ...want.map((p) => ({ p, c: s.centroids[p], text: s.label(p) }))];
    for (const item of items) {
      const p = item.p;
      const c = item.c;
      if (!c) continue;
      const cx = sx(c[ax]), cy = sy(c[ay]);
      if (cx < pad.l || cx > W - pad.r || cy < pad.t || cy > H - pad.b) continue;
      const text = item.text;
      const w = ctx.measureText(text).width;
      const options = [[cx + 7, cy], [cx - 7 - w, cy], [cx - w / 2, cy - 13], [cx - w / 2, cy + 13]];
      for (const [lx, ly] of options) {
        const bb = { x0: lx - 3, x1: lx + w + 3, y0: ly - 8, y1: ly + 8 };
        if (bb.x0 < pad.l || bb.x1 > W - pad.r) continue;
        if (placed.some((q) => bb.x0 < q.x1 && bb.x1 > q.x0 && bb.y0 < q.y1 && bb.y1 > q.y0)) continue;
        placed.push(bb);
        ctx.fillStyle = item.g ? s.anc.color(item.g) : col.ink;
        ctx.strokeStyle = col.surface;
        ctx.lineWidth = 2;
        ctx.beginPath(); ctx.arc(cx, cy, 3, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
        ctx.lineWidth = 3.5;
        ctx.lineJoin = "round";
        ctx.strokeText(text, lx, ly);
        ctx.fillStyle = p === this.hoverPop || (item.g && item.g === this.hoverAnc) ? col.ink : col.ink2;
        if (item.g) ctx.font = `italic 500 12px ${css("--font-ui")}`;
        ctx.fillText(text, lx, ly);
        ctx.font = `500 12px ${css("--font-ui")}`;
        break;
      }
    }

    // the user: 95% ellipse and marker
    if (s.user) {
      const t = s.user.t, K = s.K;
      const a = s.user.cov[ax * K + ax], b = s.user.cov[ax * K + ay], d = s.user.cov[ay * K + ay];
      const tr = (a + d) / 2, det = a * d - b * b;
      const l1 = tr + Math.sqrt(Math.max(tr * tr - det, 0)), l2 = tr - Math.sqrt(Math.max(tr * tr - det, 0));
      const ang = Math.abs(b) < 1e-15 ? (a >= d ? 0 : Math.PI / 2) : Math.atan2(l1 - a, b);
      const k = Math.sqrt(5.991);
      ctx.beginPath();
      for (let i = 0; i <= 64; i++) {
        const th = (i / 64) * Math.PI * 2;
        const ex = k * Math.sqrt(Math.max(l1, 0)) * Math.cos(th), ey = k * Math.sqrt(Math.max(l2, 0)) * Math.sin(th);
        const X = t[ax] + ex * Math.cos(ang) - ey * Math.sin(ang), Y = t[ay] + ex * Math.sin(ang) + ey * Math.cos(ang);
        if (i === 0) ctx.moveTo(sx(X), sy(Y)); else ctx.lineTo(sx(X), sy(Y));
      }
      ctx.globalAlpha = 0.12; ctx.fillStyle = col.gold; ctx.fill(); ctx.globalAlpha = 1;
      ctx.strokeStyle = col.gold; ctx.lineWidth = 1.25; ctx.stroke();
      const ux = sx(t[ax]), uy = sy(t[ay]);
      ctx.beginPath(); ctx.arc(ux, uy, 9.5, 0, Math.PI * 2); ctx.strokeStyle = col.gold; ctx.lineWidth = 1.5; ctx.stroke();
      ctx.beginPath(); ctx.arc(ux, uy, 6, 0, Math.PI * 2); ctx.fillStyle = col.ink; ctx.fill();
      ctx.strokeStyle = col.surface; ctx.lineWidth = 2; ctx.stroke();
      ctx.font = `600 13px ${css("--font-ui")}`;
      ctx.lineWidth = 3.5; ctx.strokeStyle = col.surface; ctx.strokeText(s.youLabel, ux + 13, uy - 1);
      ctx.fillStyle = col.ink; ctx.fillText(s.youLabel, ux + 13, uy - 1);
    }
    ctx.restore();
    // axis titles
    ctx.fillStyle = col.muted;
    ctx.font = `500 11px ${css("--font-ui")}`;
    ctx.textBaseline = "alphabetic";
    ctx.textAlign = "center";
    ctx.fillText(s.axisLabel(ax), pad.l + (W - pad.l - pad.r) / 2, H - 12);
    ctx.save();
    ctx.translate(14, pad.t + (H - pad.t - pad.b) / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText(s.axisLabel(ay), 0, 0);
    ctx.restore();
    ctx.textAlign = "start";
  }

  move(e) {
    const s = this.state;
    if (!s || !this.scale) return;
    const rect = this.canvas.getBoundingClientRect();
    const mx = e.clientX - rect.left, my = e.clientY - rect.top;
    const { sx, sy, xs, ys } = this.scale;
    let best = -1, bd = 14 * 14;
    for (let i = 0; i < s.n; i++) {
      const dx = sx(xs[i]) - mx, dy = sy(ys[i]) - my;
      const d = dx * dx + dy * dy;
      if (d < bd) { bd = d; best = i; }
    }
    let ancBest = -1;
    if (s.anc) {
      const K = s.K, [ax, ay] = s.axes;
      for (let i = 0; i < s.anc.n; i++) {
        const gid = s.anc.groupIds[s.anc.group[i]];
        if (!s.anc.show(gid)) continue;
        const dx = sx(s.anc.coords[i * K + ax]) - mx, dy = sy(s.anc.coords[i * K + ay]) - my;
        const d = dx * dx + dy * dy;
        if (d <= bd) { bd = d; ancBest = i; }
      }
    }
    let youHit = false;
    if (s.user) {
      const dx = sx(s.user.t[s.axes[0]]) - mx, dy = sy(s.user.t[s.axes[1]]) - my;
      youHit = dx * dx + dy * dy < 14 * 14;
    }
    const anc = !youHit && ancBest >= 0 ? s.anc.groupIds[s.anc.group[ancBest]] : null;
    const pop = youHit || anc ? null : best >= 0 ? s.pop[best] : null;
    if (pop !== this.hoverPop || anc !== this.hoverAnc) { this.hoverPop = pop; this.hoverAnc = anc; this.draw(); }
    if (youHit || pop || anc) {
      this.tooltip.hidden = false;
      this.tooltip.replaceChildren();
      const strong = document.createElement("strong");
      strong.textContent = youHit ? s.youLabel : anc ? s.anc.label(anc) : s.label(pop);
      const small = document.createElement("span");
      small.textContent = youHit ? s.youNote : anc ? s.anc.note(anc) : `${s.regionLabel(s.region[pop])} · ${s.countLabel(pop)}`;
      this.tooltip.append(strong, small);
      const tw = this.tooltip.offsetWidth;
      const left = Math.min(mx + 14, rect.width - tw - 4);
      this.tooltip.style.left = `${Math.max(4, left)}px`;
      this.tooltip.style.top = `${my + 14}px`;
    } else {
      this.tooltip.hidden = true;
    }
  }
}

// ---------------------------------------------------------------- share bar

export function shareBar(svg, shares, { colors, labelInk, labels, fmt }) {
  svg.replaceChildren();
  const W = svg.parentElement.getBoundingClientRect().width || 600;
  const H = 24;
  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  svg.setAttribute("width", W);
  svg.setAttribute("height", H);
  const clipId = `${svg.id}-clip`;
  const defs = el("defs", {}, svg);
  const clip = el("clipPath", { id: clipId }, defs);
  el("rect", { x: 0, y: 0, width: W, height: H, rx: 4 }, clip);
  const g = el("g", { "clip-path": `url(#${clipId})` }, svg);
  const visible = shares.map((v, i) => ({ v, i })).filter((s) => s.v >= 0.002);
  const gap = 2;
  const total = visible.reduce((a, s) => a + s.v, 0);
  const usable = W - gap * (visible.length - 1);
  let x = 0;
  visible.forEach(({ v, i }) => {
    const w = (v / total) * usable;
    const rect = el("rect", { x, y: 0, width: Math.max(w, 0.5), height: H, fill: colors[i] }, g);
    const title = el("title", {}, rect);
    title.textContent = `${labels[i]}: ${fmt(v)}`;
    const text = fmt(v);
    if (w > text.length * 7 + 14) {
      const t = el("text", { x: x + w / 2, y: H / 2 + 4, "text-anchor": "middle", class: "bar-label" }, g);
      t.setAttribute("fill", labelInk[i]);
      t.textContent = text;
    }
    x += w + gap;
  });
}

// ---------------------------------------------------------------- strip plot

export function stripPlot(svg, rows, user, { color, fmt, youLabel, axisFmt, minMax = 0.05 }) {
  svg.replaceChildren();
  const W = svg.parentElement.getBoundingClientRect().width || 600;
  const narrow = W < 560;
  const labelW = narrow ? 0 : Math.min(240, W * 0.32);
  const rowH = narrow ? 44 : 28;
  const top = 26, bottom = 26;
  const H = top + bottom + rows.length * rowH;
  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  svg.setAttribute("width", W);
  svg.setAttribute("height", H);
  const x0 = labelW + 8, x1 = W - 26;  // room for half of the last tick label
  const maxV = Math.max(minMax, user, ...rows.flatMap((r) => r.values)) * 1.05;
  const step = [0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.25].find((s) => maxV / s <= 6) || 0.25;
  const xmax = Math.ceil(maxV / step) * step;
  const sx = (v) => x0 + (v / xmax) * (x1 - x0);
  for (let v = 0; v <= xmax + 1e-9; v += step) {
    el("line", { x1: sx(v), x2: sx(v), y1: top - 6, y2: H - bottom + 4, class: "grid" }, svg);
    const t = el("text", { x: sx(v), y: H - 8, "text-anchor": "middle", class: "tick" }, svg);
    t.textContent = axisFmt(v);
  }
  rows.forEach((r, k) => {
    const cy = top + k * rowH + (narrow ? 30 : rowH / 2);
    const lab = el("text", { x: narrow ? x0 : labelW, y: narrow ? cy - 16 : cy + 4, "text-anchor": narrow ? "start" : "end", class: "row-label" }, svg);
    lab.textContent = fitText(r.label, narrow ? x1 - x0 : labelW - 4, `12px ${css("--font-ui")}`);
    if (lab.textContent !== r.label) el("title", {}, lab).textContent = r.label;
    const g = el("g", {}, svg);
    r.values.forEach((v, i) => {
      const jitter = ((i * 7919) % 9) - 4;
      const c = el("circle", { cx: sx(v), cy: cy + jitter, r: 3.5, fill: color, "fill-opacity": 0.7 }, g);
      el("title", {}, c).textContent = `${r.label}: ${fmt(v)}`;
    });
    const med = quantile(r.values.slice().sort((a, b) => a - b), 0.5);
    el("line", { x1: sx(med), x2: sx(med), y1: cy - 8, y2: cy + 8, class: "median" }, svg);
  });
  el("line", { x1: sx(user), x2: sx(user), y1: top - 10, y2: H - bottom + 4, class: "you-line" }, svg);
  const yt = el("text", { x: sx(user), y: top - 14, "text-anchor": sx(user) > W - 90 ? "end" : "middle", class: "you-label" }, svg);
  yt.textContent = `${youLabel} · ${fmt(user)}`;
}

// ---------------------------------------------------------------- composition rows

export function compositionRows(svg, rows, { colors, labels, fmt }) {
  svg.replaceChildren();
  const W = svg.parentElement.getBoundingClientRect().width || 600;
  const narrow = W < 560;
  const labelW = narrow ? 0 : Math.min(230, W * 0.3);
  const rowH = narrow ? 40 : 26, barH = 14, gap = 2;
  const H = rows.length * rowH + 6;
  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  svg.setAttribute("width", W);
  svg.setAttribute("height", H);
  const x0 = narrow ? 0 : labelW + 12, x1 = W - 2;
  rows.forEach((r, k) => {
    const top = k * rowH + (narrow ? 20 : (rowH - barH) / 2);
    const lab = el("text", { x: narrow ? 0 : labelW, y: narrow ? top - 6 : top + barH - 3, "text-anchor": narrow ? "start" : "end", class: r.you ? "you-label" : "row-label" }, svg);
    lab.textContent = fitText(r.label, narrow ? W : labelW - 4, `${r.you ? 600 : 400} 12px ${css("--font-ui")}`);
    const clip = el("clipPath", { id: `${svg.id}-c${k}` }, svg);
    el("rect", { x: x0, y: top, width: x1 - x0, height: barH, rx: 3 }, clip);
    const g = el("g", { "clip-path": `url(#${svg.id}-c${k})` }, svg);
    const vis = r.values.map((v, i) => ({ v, i })).filter((d) => d.v > 0.002);
    const tot = vis.reduce((a, d) => a + d.v, 0);
    const usable = x1 - x0 - gap * (vis.length - 1);
    let x = x0;
    for (const { v, i } of vis) {
      const w = (v / tot) * usable;
      const rect = el("rect", { x, y: top, width: Math.max(w, 0.5), height: barH, fill: colors[i] }, g);
      el("title", {}, rect).textContent = `${r.label} · ${labels[i]}: ${fmt(v)}`;
      x += w + gap;
    }
    if (r.you) el("rect", { x: x0 - 8, y: top, width: 3, height: barH, rx: 1.5, class: "you-mark" }, svg);
  });
}

// ---------------------------------------------------------------- karyogram

const CHROM_LEN = [249250621, 243199373, 198022430, 191154276, 180915260, 171115067, 159138663, 146364022, 141213431,
  135534747, 135006516, 133851895, 115169878, 107349540, 102531392, 90354753, 81195210, 78077248, 59128983, 63025520,
  48129895, 51304566];

export class Karyogram {
  constructor(canvas, tooltip) {
    this.canvas = canvas;
    this.tooltip = tooltip;
    new ResizeObserver(() => this.draw()).observe(canvas.parentElement);
    canvas.addEventListener("pointermove", (e) => this.move(e));
    canvas.addEventListener("pointerleave", () => { this.tooltip.hidden = true; });
  }

  set(state) { this.state = state; this.draw(); }

  draw() {
    const s = this.state;
    if (!s) return;
    const W = Math.max(280, this.canvas.parentElement.getBoundingClientRect().width);
    const rowH = 12, gap = 9, top = 4, left = 26;
    const H = top + 22 * (rowH + gap);
    const dpr = window.devicePixelRatio || 1;
    this.canvas.width = Math.round(W * dpr); this.canvas.height = Math.round(H * dpr);
    this.canvas.style.width = `${W}px`; this.canvas.style.height = `${H}px`;
    const ctx = this.canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);
    const scale = (W - left - 4) / CHROM_LEN[0];
    this.geom = { rowH, gap, top, left, scale };
    const col = { track: css("--surface-2"), edge: css("--rule"), sib: css("--s5"), muted: css("--muted") };
    ctx.font = `500 10px ${css("--font-ui")}`;
    ctx.textBaseline = "middle";
    for (let c = 0; c < 22; c++) {
      const y = top + c * (rowH + gap), w = CHROM_LEN[c] * scale;
      ctx.fillStyle = col.muted;
      ctx.textAlign = "right";
      ctx.fillText(String(c + 1), left - 8, y + rowH / 2);
      ctx.fillStyle = col.track;
      ctx.beginPath(); ctx.roundRect(left, y, w, rowH, rowH / 2); ctx.fill();
      ctx.save();
      ctx.beginPath(); ctx.roundRect(left, y, w, rowH, rowH / 2); ctx.clip();
      // called Siberian stretches only, shaded by how many copies the model puts there
      ctx.fillStyle = col.sib;
      for (const q of s.segments) {
        if (q.chrom !== c + 1) continue;
        const x0 = left + q.start * scale, x1 = left + q.end * scale;
        ctx.globalAlpha = q.copies > 1.4 ? 1 : 0.8;
        ctx.fillRect(x0, y, Math.max(x1 - x0, 1.5), rowH);
      }
      ctx.globalAlpha = 1;
      ctx.restore();
      ctx.strokeStyle = col.edge; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.roundRect(left + 0.5, y + 0.5, w - 1, rowH - 1, rowH / 2); ctx.stroke();
    }
    ctx.textAlign = "start";
  }

  move(e) {
    const s = this.state, g = this.geom;
    if (!s || !g) return;
    const r = this.canvas.getBoundingClientRect();
    const mx = e.clientX - r.left, my = e.clientY - r.top;
    const c = Math.floor((my - g.top) / (g.rowH + g.gap));
    if (c < 0 || c > 21 || mx < g.left) { this.tooltip.hidden = true; return; }
    const bp = (mx - g.left) / g.scale;
    let lo = s.start[c], hi = s.start[c + 1] - 1;
    while (lo < hi) { const mid = (lo + hi + 1) >> 1; if (s.pos[mid] <= bp) lo = mid; else hi = mid - 1; }
    const seg = s.segments.find((q) => q.chrom === c + 1 && q.start <= bp && q.end >= bp);
    this.tooltip.replaceChildren();
    const strong = document.createElement("strong");
    strong.textContent = s.label(c + 1, bp, seg);
    const small = document.createElement("span");
    small.textContent = s.note(s.copies[lo]);
    this.tooltip.append(strong, small);
    this.tooltip.hidden = false;
    this.tooltip.style.left = `${Math.min(mx + 14, r.width - this.tooltip.offsetWidth - 4)}px`;
    this.tooltip.style.top = `${my + 14}px`;
  }
}
