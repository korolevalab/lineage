// Runs the whole analysis off the main thread. The file arrives as an ArrayBuffer and
// never leaves this browser: the worker only fetches the reference model from the
// page's own origin.
import { loadModel } from "./model.js";
import { readUpload, parseRaw } from "./parse.js";
import { analyze, traits, polyScores, neanderthal, pgx } from "./analysis.js";

const modelReady = loadModel(new URL("../model", import.meta.url).href);
const traitsReady = fetch(new URL("../model/traits.json", import.meta.url).href).then((r) => (r.ok ? r.json() : [])).catch(() => []);
const pgxReady = fetch(new URL("../model/pgx.json", import.meta.url).href).then((r) => (r.ok ? r.json() : null)).catch(() => null);
const neaReady = fetch(new URL("../model/neanderthal.json", import.meta.url).href).then((r) => (r.ok ? r.json() : null)).catch(() => null);
const scoresReady = fetch(new URL("../model/scores.json", import.meta.url).href).then((r) => (r.ok ? r.json() : { traits: [] })).catch(() => ({ traits: [] }));

self.onmessage = async (event) => {
  try {
    self.postMessage({ step: "read" });
    let raw;
    try {
      const defs = await traitsReady, scoreDefs = await scoresReady;
      const nea = await neaReady;
      const want = new Set([...defs.flatMap((d) => d.snps.map((x) => x.rsid)), ...scoreDefs.traits.flatMap((d) => d.snps.map((x) => x[0])),
        ...(nea ? nea.known.map((k) => k.rsid) : []), ...((await pgxReady)?.genes.flatMap((g) => g.variants.map((v) => v[0])) ?? [])]);
      raw = parseRaw(await readUpload(event.data.buffer), want);
    } catch {
      self.postMessage({ error: "parse" });
      return;
    }
    if (!raw.chrom.length) { self.postMessage({ error: "parse" }); return; }
    if (raw.build === 38) { self.postMessage({ error: "build38" }); return; }
    const model = await modelReady;
    const result = analyze(model, raw, (step) => self.postMessage({ step }));
    if (result.error === "too-few") { self.postMessage({ error: "few", n: result.stats.called }); return; }
    result.traits = traits(await traitsReady, raw);
    result.scores = polyScores((await scoresReady).traits, raw);
    result.neanderthal = neanderthal(await neaReady, raw);
    result.pgx = pgx(await pgxReady, raw);
    self.postMessage({ result });
  } catch (e) {
    self.postMessage({ error: "parse", detail: String(e) });
  }
};
