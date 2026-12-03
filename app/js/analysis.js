// The analysis a user's file goes through, identical to pipeline/analyze.py:
// match SNPs to the model, project onto each map view (least squares on the observed
// SNPs, delete-one-block jackknife for the uncertainty), rank population centroids,
// and estimate ancestry components (EM + SQUAREM, jackknife confidence intervals).

const BASES = "ACGT";
const COMPLEMENT = { A: "T", C: "G", G: "C", T: "A" };
const EPS = 1e-6;

export function matchGenotypes(model, raw) {
  const { M, key, arrays } = model;
  const dose = new Int8Array(M).fill(-1);
  const seen = new Uint8Array(M);
  const flippedDose = new Int8Array(M).fill(-1);
  let autosomal = 0, matched = 0, called = 0, mismatched = 0, flipped = 0;
  for (let i = 0; i < raw.chrom.length; i++) {
    const c = raw.chrom[i];
    if (c > 22) continue;
    autosomal++;
    const j = key.get(c * 268435456 + raw.pos[i]);
    if (j === undefined || seen[j]) continue;
    seen[j] = 1;
    matched++;
    const g = raw.geno[i];
    if (!g) continue;
    const a1 = BASES[arrays.snp_a1[j]], a2 = BASES[arrays.snp_a2[j]];
    const x = g[0], y = g[1];
    if ((x === a1 || x === a2) && (y === a1 || y === a2)) {
      dose[j] = (x === a1) + (y === a1);
      called++;
    } else {
      const cx = COMPLEMENT[x], cy = COMPLEMENT[y];
      if ((cx === a1 || cx === a2) && (cy === a1 || cy === a2)) {
        flippedDose[j] = (cx === a1) + (cy === a1);
        flipped++;
      } else mismatched++;
    }
  }
  // A file reported on the opposite strand: nearly every call matches only after complementing.
  let strand = "forward";
  if (flipped > 0.5 * (called + flipped)) {
    strand = "reverse";
    for (let j = 0; j < M; j++) dose[j] = flippedDose[j];
    called = flipped;
  }
  return { dose, stats: { rows: raw.chrom.length, autosomal, matched, called, mismatched, flipped, strand } };
}

function solve(A, b, K) {
  // Gaussian elimination with partial pivoting on a copy
  const a = Float64Array.from(A), x = Float64Array.from(b);
  for (let i = 0; i < K; i++) {
    let piv = i;
    for (let r = i + 1; r < K; r++) if (Math.abs(a[r * K + i]) > Math.abs(a[piv * K + i])) piv = r;
    if (piv !== i) {
      for (let c = 0; c < K; c++) [a[i * K + c], a[piv * K + c]] = [a[piv * K + c], a[i * K + c]];
      [x[i], x[piv]] = [x[piv], x[i]];
    }
    const d = a[i * K + i];
    for (let r = i + 1; r < K; r++) {
      const f = a[r * K + i] / d;
      if (!f) continue;
      for (let c = i; c < K; c++) a[r * K + c] -= f * a[i * K + c];
      x[r] -= f * x[i];
    }
  }
  for (let i = K - 1; i >= 0; i--) {
    let s = x[i];
    for (let c = i + 1; c < K; c++) s -= a[i * K + c] * x[c];
    x[i] = s / a[i * K + i];
  }
  return x;
}

export function project(model, viewName, dose) {
  const { M, K } = model;
  const B = model.meta.jackknife_blocks;
  const view = model.views[viewName];
  const A = new Float64Array(K * K), b = new Float64Array(K);
  const Ab = Array.from({ length: B }, () => new Float64Array(K * K));
  const bb = Array.from({ length: B }, () => new Float64Array(K));
  let used = 0;
  for (let j = 0; j < M; j++) {
    const g = dose[j];
    const p = view.p[j];
    if (g < 0 || p < 0) continue;
    const x = (g - 2 * p) / Math.sqrt(2 * p * (1 - p));
    const blk = Math.floor((j * B) / M);
    const AB = Ab[blk], bB = bb[blk];
    const o = j * K;
    for (let r = 0; r < K; r++) {
      const wr = view.W[o + r];
      b[r] += wr * x;
      bB[r] += wr * x;
      for (let c = r; c < K; c++) {
        const v = wr * view.W[o + c];
        A[r * K + c] += v;
        AB[r * K + c] += v;
      }
    }
    used++;
  }
  const symm = (m) => { for (let r = 0; r < K; r++) for (let c = 0; c < r; c++) m[r * K + c] = m[c * K + r]; return m; };
  symm(A);
  const t = solve(A, b, K);
  const reps = [];
  for (let k = 0; k < B; k++) {
    const Ak = symm(A.map((v, i) => v - Ab[k][i]));
    for (let r = 0; r < K; r++) for (let c = 0; c < r; c++) Ak[r * K + c] = Ak[c * K + r];
    reps.push(solve(Ak, b.map((v, i) => v - bb[k][i]), K));
  }
  const mean = new Float64Array(K);
  for (const r of reps) for (let i = 0; i < K; i++) mean[i] += r[i] / B;
  const cov = new Float64Array(K * K);
  for (const r of reps) for (let i = 0; i < K; i++) for (let c = 0; c < K; c++) cov[i * K + c] += ((B - 1) / B) * (r[i] - mean[i]) * (r[c] - mean[c]);
  return { t: Array.from(t), cov: Array.from(cov), used };
}

export function nearest(model, viewName, t, n = 12) {
  const v = model.meta.views[viewName];
  const rows = [];
  for (const pop of v.populations) {
    const c = v.centroids[pop];
    let d = 0;
    for (let i = 0; i < c.length; i++) d += (t[i] - c[i]) ** 2;
    d = Math.sqrt(d);
    const spread = v.spread[pop];
    let lo = 0, hi = spread.length;
    while (lo < hi) { const mid = (lo + hi) >> 1; if (spread[mid] <= d) lo = mid + 1; else hi = mid; }
    rows.push({ pop, d, typical: lo / spread.length, validation: v.validation[pop] });
  }
  rows.sort((a, b) => a.d - b.d);
  return rows.slice(0, n);
}

// ---------------------------------------------------------------- components

function emStep(q, F, S, idx, g, h, n2) {
  const acc = new Float64Array(S);
  for (let u = 0; u < idx.length; u++) {
    const o = idx[u] * S;
    let p = 0;
    for (let k = 0; k < S; k++) p += q[k] * F[o + k];
    p = Math.min(Math.max(p, EPS), 1 - EPS);
    const a = g[u] / p, c = h[u] / (1 - p);
    for (let k = 0; k < S; k++) acc[k] += a * F[o + k] + c * (1 - F[o + k]);
  }
  for (let k = 0; k < S; k++) acc[k] *= q[k] / n2;
  return acc;
}

function loglik(q, F, S, idx, g, h) {
  let ll = 0;
  for (let u = 0; u < idx.length; u++) {
    const o = idx[u] * S;
    let p = 0;
    for (let k = 0; k < S; k++) p += q[k] * F[o + k];
    p = Math.min(Math.max(p, EPS), 1 - EPS);
    ll += g[u] * Math.log(p) + h[u] * Math.log(1 - p);
  }
  return ll;
}

export function emSquarem(F, S, idx, g, h, q0, maxCycles = 400, tol = 1e-7) {
  const n2 = 2 * idx.length;
  let q = q0 ? Float64Array.from(q0) : new Float64Array(S).fill(1 / S);
  for (let it = 0; it < maxCycles; it++) {
    const q1 = emStep(q, F, S, idx, g, h, n2);
    const q2 = emStep(q1, F, S, idx, g, h, n2);
    let nr = 0, nv = 0;
    const r = new Float64Array(S), v = new Float64Array(S);
    for (let k = 0; k < S; k++) {
      r[k] = q1[k] - q[k];
      v[k] = q2[k] - 2 * q1[k] + q[k];
      nr += r[k] * r[k];
      nv += v[k] * v[k];
    }
    let alpha = nv > 0 ? -Math.sqrt(nr) / Math.sqrt(nv) : -1;
    alpha = Math.min(alpha, -1);
    const qx = new Float64Array(S);
    let s = 0;
    for (let k = 0; k < S; k++) {
      qx[k] = Math.max(q[k] - 2 * alpha * r[k] + alpha * alpha * v[k], 1e-12);
      s += qx[k];
    }
    for (let k = 0; k < S; k++) qx[k] /= s;
    let q3 = emStep(qx, F, S, idx, g, h, n2);
    if (loglik(q3, F, S, idx, g, h) < loglik(q2, F, S, idx, g, h)) q3 = q2;
    let change = 0;
    for (let k = 0; k < S; k++) change = Math.max(change, Math.abs(q3[k] - q[k]));
    q = q3;
    if (change <= tol) break;
  }
  return q;
}

export function components(model, dose, F = model.F, S = model.S) {
  const { M } = model;
  const B = model.meta.jackknife_blocks;
  const idx = [], g = [], h = [], blockOf = [];
  for (let j = 0; j < M; j++) {
    if (dose[j] < 0) continue;
    idx.push(j);
    g.push(dose[j]);
    h.push(2 - dose[j]);
    blockOf.push(Math.floor((j * B) / M));
  }
  const q = emSquarem(F, S, idx, g, h);
  const reps = [];
  for (let k = 0; k < B; k++) {
    const keep = [];
    for (let u = 0; u < idx.length; u++) if (blockOf[u] !== k) keep.push(u);
    reps.push(emSquarem(F, S, keep.map((u) => idx[u]), keep.map((u) => g[u]), keep.map((u) => h[u]), q, 60, 1e-6));
  }
  const se = new Float64Array(S);
  for (let s = 0; s < S; s++) {
    let m = 0;
    for (const r of reps) m += r[s] / B;
    let v = 0;
    for (const r of reps) v += (r[s] - m) ** 2;
    se[s] = Math.sqrt(((B - 1) / B) * v);
  }
  return { q: Array.from(q), se: Array.from(se) };
}

export function analyze(model, raw, onStep = () => {}) {
  onStep("match");
  const { dose, stats } = matchGenotypes(model, raw);
  const result = { stats, build: raw.build, vendor: raw.vendor, views: {} };
  if (stats.called < 1000) return { ...result, error: "too-few" };
  onStep("project");
  for (const name of Object.keys(model.views)) {
    const pr = project(model, name, dose);
    result.views[name] = { ...pr, nearest: nearest(model, name, pr.t) };
  }
  onStep("components");
  result.components = components(model, dose);
  if (model.Fanc) {
    onStep("ancient");
    result.ancient = components(model, dose, model.Fanc, model.Sanc);
  }
  if (model.paint) {
    onStep("painting");
    result.painting = painting(model, dose);
  }
  return result;
}

// ---------------------------------------------------------------- traits

export function traits(defs, raw) {
  // fall back to GRCh37 position when a file names a SNP differently (e.g. 23andMe "i" IDs)
  const byPos = new Map();
  const wanted = new Set(defs.flatMap((d) => d.snps.filter((s) => s.pos37).map((s) => s.pos37[0] * 268435456 + s.pos37[1])));
  for (let i = 0; i < raw.chrom.length; i++) {
    const k = raw.chrom[i] * 268435456 + raw.pos[i];
    if (wanted.has(k)) byPos.set(k, raw.geno[i]);
  }
  return defs.map((d) => {
    const calls = d.snps.map((s) => {
      let g = raw.byRsid?.get(s.rsid);
      if (!g && s.pos37) g = byPos.get(s.pos37[0] * 268435456 + s.pos37[1]);
      return { rsid: s.rsid, genotype: g || "", count: g ? (g[0] === s.allele) + (g[1] === s.allele) : null };
    });
    let key = null;
    if (calls.every((c) => c.count !== null)) {
      if (d.rule === "haplotype") key = calls.every((c) => c.count === calls[0].count) ? String(calls[0].count) : "mixed";
      else key = String(calls.reduce((a, c) => a + c.count, 0));
    }
    return { id: d.id, key, calls };
  });
}

// ---------------------------------------------------------------- GWAS Catalog trait scores

// erf, Abramowitz & Stegun 7.1.26 (|error| < 1.5e-7)
function erf(x) {
  const t = 1 / (1 + 0.3275911 * Math.abs(x));
  const y = 1 - ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
  return x >= 0 ? y : -y;
}

export function polyScores(defs, raw) {
  const byPos = new Map();
  const wanted = new Set(defs.flatMap((d) => d.snps.map((s) => s[1] * 268435456 + s[2])));
  for (let i = 0; i < raw.chrom.length; i++) {
    const k = raw.chrom[i] * 268435456 + raw.pos[i];
    if (wanted.has(k)) byPos.set(k, raw.geno[i]);
  }
  const out = {};
  for (const d of defs) {
    let S = 0, muE = 0, varE = 0, muF = 0, varF = 0, used = 0;
    for (const [rs, c, pos, a, w, fe, ff, alleles] of d.snps) {
      const g = raw.byRsid?.get(rs) || byPos.get(c * 268435456 + pos) || "";
      if (!g || !alleles.includes(g[0]) || !alleles.includes(g[1])) continue;
      used++;
      S += w * ((g[0] === a) + (g[1] === a));
      muE += 2 * fe * w; varE += 2 * fe * (1 - fe) * w * w;
      muF += 2 * ff * w; varF += 2 * ff * (1 - ff) * w * w;
    }
    if (used < 5) continue;
    const zE = varE > 0 ? (S - muE) / Math.sqrt(varE) : 0, zF = varF > 0 ? (S - muF) / Math.sqrt(varF) : 0;
    out[d.id] = { used, eur: { z: zE, pct: 0.5 * (1 + erf(zE / Math.SQRT2)) }, fin: { z: zF, pct: 0.5 * (1 + erf(zF / Math.SQRT2)) } };
  }
  return out;
}

// ---------------------------------------------------------------- chromosome painting
// Admixture HMM on unphased genotypes, mirroring pipeline/painting.py: hidden state =
// number of Siberian copies (0, 1, 2); pulse model with share alpha, t generations ago.

const PAINT_EPS = 0.01;
const PAINT_ALPHAS = [0.002, 0.005, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.1, 0.12, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6];

function paintEmissions(g, pA, pB) {
  const M = g.length, E = new Float64Array(M * 3);
  for (let j = 0; j < M; j++) {
    const a = pA[j], b = pB[j];
    for (let k = 0; k < 3; k++) {
      const p = k === 2 ? b : a, q = k === 0 ? a : b;
      let P = 1;
      if (g[j] === 2) P = p * q;
      else if (g[j] === 0) P = (1 - p) * (1 - q);
      else if (g[j] === 1) P = 1 - p * q - (1 - p) * (1 - q);
      E[j * 3 + k] = g[j] < 0 ? 1 : (1 - PAINT_EPS) * P + PAINT_EPS / 3;
    }
  }
  return E;
}

function paintTransition(alpha, t, d, T) {
  const s = 1 - Math.exp(-t * d), qab = alpha * s, qba = (1 - alpha) * s, sb = 1 - qba;
  T[0] = (1 - qab) ** 2; T[1] = 2 * qab * (1 - qab); T[2] = qab * qab;
  T[6] = qba * qba; T[7] = 2 * sb * qba; T[8] = sb * sb;
  T[3] = (1 - qab) * (1 - sb); T[5] = qab * sb; T[4] = 1 - T[3] - T[5];
}

function paintLoglik(E, gpos, chromStart, alpha, t) {
  const T = new Float64Array(9);
  let ll = 0;
  for (let c = 0; c < chromStart.length - 1; c++) {
    const s0 = chromStart[c], s1 = chromStart[c + 1];
    let f0 = (1 - alpha) ** 2 * E[s0 * 3], f1 = 2 * alpha * (1 - alpha) * E[s0 * 3 + 1], f2 = alpha * alpha * E[s0 * 3 + 2];
    let s = f0 + f1 + f2; ll += Math.log(s); f0 /= s; f1 /= s; f2 /= s;
    for (let j = s0 + 1; j < s1; j++) {
      paintTransition(alpha, t, Math.max(gpos[j] - gpos[j - 1], 0), T);
      const n0 = (f0 * T[0] + f1 * T[3] + f2 * T[6]) * E[j * 3];
      const n1 = (f0 * T[1] + f1 * T[4] + f2 * T[7]) * E[j * 3 + 1];
      const n2 = (f0 * T[2] + f1 * T[5] + f2 * T[8]) * E[j * 3 + 2];
      s = n0 + n1 + n2; ll += Math.log(s); f0 = n0 / s; f1 = n1 / s; f2 = n2 / s;
    }
  }
  return ll;
}

function paintPosterior(E, gpos, chromStart, alpha, t) {
  const M = gpos.length, post = new Float64Array(M * 3), F = new Float64Array(M * 3), T = new Float64Array(9);
  for (let c = 0; c < chromStart.length - 1; c++) {
    const s0 = chromStart[c], s1 = chromStart[c + 1];
    F[s0 * 3] = (1 - alpha) ** 2 * E[s0 * 3]; F[s0 * 3 + 1] = 2 * alpha * (1 - alpha) * E[s0 * 3 + 1]; F[s0 * 3 + 2] = alpha * alpha * E[s0 * 3 + 2];
    let s = F[s0 * 3] + F[s0 * 3 + 1] + F[s0 * 3 + 2];
    for (let k = 0; k < 3; k++) F[s0 * 3 + k] /= s;
    for (let j = s0 + 1; j < s1; j++) {
      paintTransition(alpha, t, Math.max(gpos[j] - gpos[j - 1], 0), T);
      const p = (j - 1) * 3;
      for (let k = 0; k < 3; k++) F[j * 3 + k] = (F[p] * T[k] + F[p + 1] * T[3 + k] + F[p + 2] * T[6 + k]) * E[j * 3 + k];
      s = F[j * 3] + F[j * 3 + 1] + F[j * 3 + 2];
      for (let k = 0; k < 3; k++) F[j * 3 + k] /= s;
    }
    let b0 = 1, b1 = 1, b2 = 1;
    for (let k = 0; k < 3; k++) post[(s1 - 1) * 3 + k] = F[(s1 - 1) * 3 + k];
    for (let j = s1 - 2; j >= s0; j--) {
      paintTransition(alpha, t, Math.max(gpos[j + 1] - gpos[j], 0), T);
      const e0 = E[(j + 1) * 3] * b0, e1 = E[(j + 1) * 3 + 1] * b1, e2 = E[(j + 1) * 3 + 2] * b2;
      b0 = T[0] * e0 + T[1] * e1 + T[2] * e2; b1 = T[3] * e0 + T[4] * e1 + T[5] * e2; b2 = T[6] * e0 + T[7] * e1 + T[8] * e2;
      s = b0 + b1 + b2; b0 /= s; b1 /= s; b2 /= s;
      const q0 = F[j * 3] * b0, q1 = F[j * 3 + 1] * b1, q2 = F[j * 3 + 2] * b2, qs = q0 + q1 + q2;
      post[j * 3] = q0 / qs; post[j * 3 + 1] = q1 / qs; post[j * 3 + 2] = q2 / qs;
    }
  }
  return post;
}

export function painting(model, dose) {
  const P = model.paint;
  if (!P) return null;
  const E = paintEmissions(dose, P.pA, P.pB);
  let best = { ll: -Infinity }, noAdmix = -Infinity;
  const profile = new Map();
  for (const alpha of PAINT_ALPHAS) {
    for (const t of P.times) {
      const ll = paintLoglik(E, P.gpos, P.chromStart, alpha, t);
      if (ll > best.ll) best = { ll, alpha, t };
      if (alpha === PAINT_ALPHAS[0]) noAdmix = Math.max(noAdmix, ll);
      profile.set(t, Math.max(profile.get(t) ?? -Infinity, ll));
    }
  }
  const ok = P.times.filter((t) => profile.get(t) >= best.ll - 1.92);
  const post = paintPosterior(E, P.gpos, P.chromStart, best.alpha, best.t);
  const copies = new Float32Array(P.gpos.length);
  for (let j = 0; j < copies.length; j++) copies[j] = post[j * 3 + 1] + 2 * post[j * 3 + 2];
  // Siberian pieces: runs where at least one copy is Siberian with posterior > 0.5
  const segments = [];
  const { arrays } = model;
  for (let c = 0; c < P.chromStart.length - 1; c++) {
    let run = -1;
    for (let j = P.chromStart[c]; j < P.chromStart[c + 1]; j++) {
      const sib = post[j * 3 + 1] + post[j * 3 + 2] > 0.5, last = j === P.chromStart[c + 1] - 1;
      if (sib && run < 0) run = j;
      if ((!sib || last) && run >= 0) {
        const end = sib ? j : j - 1;
        if (end > run) {
          let cs = 0;
          for (let i = run; i <= end; i++) cs += copies[i];
          segments.push({ chrom: arrays.snp_chrom[run], start: arrays.snp_pos[run], end: arrays.snp_pos[end], cM: 100 * (P.gpos[end] - P.gpos[run]), copies: cs / (end - run + 1) });
        }
        run = -1;
      }
    }
  }
  return { alpha: best.alpha, t: best.t, tLo: Math.min(...ok), tHi: Math.max(...ok), gain: best.ll - noAdmix, copies: Array.from(copies), segments };
}

// ---------------------------------------------------------------- Neanderthal alleles

export function neanderthal(def, raw) {
  if (!def) return null;
  const byPos = new Map();
  for (let i = 0; i < raw.chrom.length; i++) byPos.set(raw.chrom[i] * 268435456 + raw.pos[i], raw.geno[i]);
  const copiesAt = (rows) => {
    const out = [];
    for (const [c, pos, nea, other] of rows) {
      const g = byPos.get(c * 268435456 + pos);
      if (!g || ![nea, other].includes(g[0]) || ![nea, other].includes(g[1])) continue;
      out.push((g[0] === nea) + (g[1] === nea));
    }
    return out;
  };
  const cu = copiesAt(def.sites), cn = copiesAt(def.control);
  if (cu.length < 50) return null;
  const sum = (a) => a.reduce((x, y) => x + y, 0);
  const err = cn.length ? sum(cn) / cn.length : 0;
  const rate = (sum(cu) - err * cu.length) / (2 * cu.length);
  // bootstrap over sites with a fixed-seed generator, so the interval is reproducible
  let seed = 12345;
  const rnd = () => ((seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648);
  const boot = [];
  for (let b = 0; b < 500; b++) {
    let s1 = 0, s2 = 0;
    for (let i = 0; i < cu.length; i++) s1 += cu[Math.floor(rnd() * cu.length)];
    for (let i = 0; i < cn.length; i++) s2 += cn[Math.floor(rnd() * cn.length)];
    const e = cn.length ? s2 / cn.length : 0;
    boot.push((s1 - e * cu.length) / (2 * cu.length));
  }
  boot.sort((a, b) => a - b);
  const all = Object.values(def.europeans).flat().sort((a, b) => a - b);
  const median = all[Math.floor(all.length / 2)];
  // mid-rank percentile on 5-decimal values, ties count half (as pipeline/neanderthal.py)
  const x5 = Math.round(rate * 1e5) / 1e5;
  const pct = (all.filter((x) => x < x5).length + 0.5 * all.filter((x) => x === x5).length) / all.length;
  const known = def.known.map((k) => {
    const g = raw.byRsid?.get(k.rsid) || byPos.get(k.chrom * 268435456 + k.pos) || "";
    return { id: k.id, genotype: g, count: g ? (g[0] === k.allele) + (g[1] === k.allele) : null };
  });
  return { sites: cu.length, copies: sum(cu), rate, lo: boot[12], hi: boot[487], pct, relative: rate / median, median,
    percent: def.median_percent * rate / median, percentLo: def.median_percent * boot[12] / median, percentHi: def.median_percent * boot[487] / median, known };
}

// ---------------------------------------------------------------- pharmacogenomics (measured variants only)

export function pgx(defs, raw) {
  if (!defs) return null;
  const byPos = new Map();
  const wanted = new Set(defs.genes.flatMap((g) => g.variants.map((v) => v[3] * 268435456 + v[4])));
  for (let i = 0; i < raw.chrom.length; i++) {
    const k = raw.chrom[i] * 268435456 + raw.pos[i];
    if (wanted.has(k)) byPos.set(k, raw.geno[i]);
  }
  return defs.genes.map((g) => {
    const calls = g.variants.map(([rs, allele, label, c, pos]) => {
      const geno = raw.byRsid?.get(rs) || byPos.get(c * 268435456 + pos) || "";
      return { rs, label, genotype: geno, count: geno ? (geno[0] === allele) + (geno[1] === allele) : null };
    });
    const n = (i) => calls[i].count;
    let phenotype = null, note = null;
    const all = calls.every((x) => x.count !== null);
    switch (g.rule) {
      case "cyp2c19":
        if (all) { const lof = n(0) + n(1); phenotype = lof === 0 ? ["normal", "rapid", "ultrarapid"][Math.min(n(2), 2)] : lof === 1 ? "intermediate" : "poor"; }
        break;
      case "cyp2c9":
        if (all) { const s = 2 - 0.5 * n(0) - n(1); phenotype = s >= 2 ? "normal" : s >= 1 ? "intermediate" : "poor"; }
        break;
      case "vkorc1": if (all) phenotype = ["typical", "increased", "high"][n(0)]; break;
      case "slco1b1": if (all) phenotype = ["normal", "decreased", "poor"][n(0)]; break;
      case "tpmt": if (all) phenotype = ["normal", "intermediate", "poor"][Math.min(2, Math.max(n(0), n(1)) + n(2))]; break;
      case "dpyd": {
        // *13 is very rare; if only it is missing, call the gene without it and say so
        const core = [0, 2, 3].every((i) => n(i) !== null);
        if (core) {
          const s = 2 - n(0) - (n(1) ?? 0) - 0.5 * n(2) - 0.5 * n(3);
          phenotype = s >= 2 ? "normal" : s >= 1 ? "intermediate" : "poor";
          if (n(1) === null) note = "noStar13";
        }
        break;
      }
      case "cyp3a5": if (all) phenotype = ["normal", "intermediate", "poor"][n(0)]; break;
      case "carrier": if (all) phenotype = n(0) > 0 ? "carrier" : "none"; break;
      default: if (all) phenotype = ["normal", "intermediate", "poor"][n(0)];
    }
    return { id: g.id, phenotype, note, calls };
  });
}
