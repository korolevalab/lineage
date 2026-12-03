// Load the reference model written by pipeline/build_model.py: model.json describes the
// arrays packed into model.bin (offset, dtype, shape).

const TYPED = {
  uint8: Uint8Array, int8: Int8Array, uint16: Uint16Array, int16: Int16Array,
  uint32: Uint32Array, int32: Int32Array, float32: Float32Array, float64: Float64Array,
};

export function unpackModel(meta, buffer) {
  const arrays = {};
  for (const [name, a] of Object.entries(meta.arrays)) {
    const T = TYPED[a.dtype];
    const length = a.shape.reduce((x, y) => x * y, 1);
    arrays[name] = new T(buffer, a.offset, length);
  }
  const M = meta.n_snps;
  const K = meta.n_pcs;
  const views = {};
  for (const [name, v] of Object.entries(meta.views)) {
    const Wq = arrays[`${name}_W`];
    const W = new Float64Array(M * K);
    for (let j = 0; j < M; j++) for (let k = 0; k < K; k++) W[j * K + k] = Wq[j * K + k] * v.W_scale[k];
    views[name] = { ...v, W, p: arrays[`${name}_p`], show: arrays[`${name}_show`], coords: arrays[`${name}_coords`],
      ancCoords: arrays[`${name}_anc_coords`] };
  }
  const S = Object.keys(meta.sources).length;
  const Fq = arrays.source_F;
  const F = new Float64Array(M * S);
  for (let i = 0; i < M * S; i++) F[i] = (Fq[i] + 0.5) / 65536;
  let Fanc = null, Sanc = 0;
  if (arrays.anc_source_F) {
    Sanc = meta.ancient_sources.order.length;
    Fanc = new Float64Array(M * Sanc);
    for (let i = 0; i < M * Sanc; i++) Fanc[i] = (arrays.anc_source_F[i] + 0.5) / 65536;
  }
  let paint = null;
  if (arrays.paint_pA && meta.paint) {
    const pA = new Float64Array(M), pB = new Float64Array(M);
    for (let j = 0; j < M; j++) { pA[j] = (arrays.paint_pA[j] + 0.5) / 65536; pB[j] = (arrays.paint_pB[j] + 0.5) / 65536; }
    const chromStart = [0];
    for (let j = 1; j < M; j++) if (arrays.snp_chrom[j] !== arrays.snp_chrom[j - 1]) chromStart.push(j);
    chromStart.push(M);
    paint = { pA, pB, gpos: arrays.snp_gpos, chromStart, times: meta.paint.times };
  }
  const key = new Map();
  for (let j = 0; j < M; j++) key.set(arrays.snp_chrom[j] * 268435456 + arrays.snp_pos[j], j);
  return { meta, arrays, views, F, S, Fanc, Sanc, paint, M, K, key };
}

export async function loadModel(base) {
  const [meta, buffer] = await Promise.all([
    fetch(`${base}/model.json`).then((r) => { if (!r.ok) throw new Error("model"); return r.json(); }),
    fetch(`${base}/model.bin`).then((r) => { if (!r.ok) throw new Error("model"); return r.arrayBuffer(); }),
  ]);
  return unpackModel(meta, buffer);
}
