// Run the browser analysis code (app/js) in Node on a raw file and compare it with
// pipeline/analyze.py output. Prints only aggregate numbers.
//
//   node pipeline/check_app.mjs app/model data/raw/file.csv data/derived/ancestry_py.json [painting.json]
//
// The optional last file is a painting of the same raw file by pipeline/painting.py run on
// the model's quantised frequencies (fields alpha, t, t_lo, t_hi, copies); without it the
// JS painting is printed on its own.

import { readFile } from "node:fs/promises";
import { unpackModel } from "../app/js/model.js";
import { readUpload, parseRaw } from "../app/js/parse.js";
import { analyze, polyScores } from "../app/js/analysis.js";

const [modelDir, rawPath, pyPath, paintPath] = process.argv.slice(2);
const meta = JSON.parse(await readFile(`${modelDir}/model.json`, "utf8"));
const bin = await readFile(`${modelDir}/model.bin`);
const model = unpackModel(meta, bin.buffer.slice(bin.byteOffset, bin.byteOffset + bin.byteLength));
const t0 = performance.now();
const scoreDefs = JSON.parse(await readFile(`${modelDir}/scores.json`, "utf8")).traits;
const raw = parseRaw(await readUpload(await readFile(rawPath)), new Set(scoreDefs.flatMap((d) => d.snps.map((x) => x[0]))));
const t1 = performance.now();
const res = analyze(model, raw);
const t2 = performance.now();
console.log(`parse ${(t1 - t0).toFixed(0)} ms, analyze ${(t2 - t1).toFixed(0)} ms; vendor ${raw.vendor}, build ${raw.build}`);
console.log("match:", res.stats);
const scoresPath = process.argv[5];
if (scoresPath) {
  const py = JSON.parse(await readFile(scoresPath, "utf8"));
  const js = polyScores(scoreDefs, raw);
  const diffs = Object.keys(py).map((k) => Math.abs(py[k].eur.pct - js[k].eur.pct));
  const sameUsed = Object.keys(py).every((k) => py[k].used === js[k].used);
  console.log(`scores: ${Object.keys(js).length} traits, max |Δ percentile| ${Math.max(...diffs).toExponential(2)}, same SNP counts: ${sameUsed}`);
}
if (pyPath) {
  const py = JSON.parse(await readFile(pyPath, "utf8"));
  let worst = 0;
  for (const [name, v] of Object.entries(py.views)) {
    const js = res.views[name];
    const dt = Math.max(...v.t.map((x, i) => Math.abs(x - js.t[i])));
    const dc = Math.max(...v.cov.map((x, i) => Math.abs(x - js.cov[i])));
    const sameOrder = v.nearest.every((r, i) => r.pop === js.nearest[i].pop);
    console.log(`${name}: max |Δt| ${dt.toExponential(2)}, max |Δcov| ${dc.toExponential(2)}, nearest order identical: ${sameOrder}, used ${js.used} vs ${v.used}`);
    worst = Math.max(worst, dt);
  }
  const dq = Math.max(...py.components.q.map((x, i) => Math.abs(x - res.components.q[i])));
  const ds = Math.max(...py.components.se.map((x, i) => Math.abs(x - res.components.se[i])));
  console.log(`components: max |Δq| ${dq.toExponential(2)}, max |Δse| ${ds.toExponential(2)}`);
  console.log("JS q:", res.components.q.map((x) => (100 * x).toFixed(2)).join(" "));
  if (res.painting) {
    const js = `painting: JS alpha ${res.painting.alpha} t ${res.painting.t} (${res.painting.tLo}–${res.painting.tHi}); pieces ${res.painting.segments.length}`;
    if (paintPath) {
      const pq = JSON.parse(await readFile(paintPath, "utf8"));
      const dc = Math.max(...pq.copies.map((x, i) => Math.abs(x - res.painting.copies[i])));
      console.log(`${js}; Python ${pq.alpha} ${pq.t} (${pq.t_lo}–${pq.t_hi}); max |Δ copies| ${dc.toExponential(2)}`);
    } else console.log(js);
  }
  if (py.ancient) {
    const da = Math.max(...py.ancient.q.map((x, i) => Math.abs(x - res.ancient.q[i])));
    console.log(`ancient: max |Δq| ${da.toExponential(2)}; JS ${res.ancient.q.map((x) => (100 * x).toFixed(2)).join(" ")}`);
  }
}
