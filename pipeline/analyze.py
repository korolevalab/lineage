"""Analyse one raw DNA file against the built model, the same way the browser app does.

    python3 -I pipeline/analyze.py app/model data/raw/MyHeritage_raw_dna_data.csv [--json out.json]

Used to cross-check app/js/analysis.js (pipeline/check_app.mjs runs the JS on the same
file) and to get results without a browser. Prints only aggregate results.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import rawfile  # noqa: E402
from mixture import em_batch  # noqa: E402

COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


def load(model_dir):
    meta = json.loads((Path(model_dir) / "model.json").read_text())
    blob = (Path(model_dir) / "model.bin").read_bytes()
    arrays = {}
    for name, a in meta["arrays"].items():
        n = int(np.prod(a["shape"]))
        arrays[name] = np.frombuffer(blob, a["dtype"], n, a["offset"]).reshape(a["shape"])
    return meta, arrays


def match(meta, arrays, rows):
    key = {(int(c), int(p)): j for j, (c, p) in enumerate(zip(arrays["snp_chrom"], arrays["snp_pos"]))}
    M = meta["n_snps"]
    dose, flipped_dose = np.full(M, -1, np.int8), np.full(M, -1, np.int8)
    seen = np.zeros(M, bool)
    stats = dict(rows=len(rows), autosomal=0, matched=0, called=0, mismatched=0, flipped=0)
    for c, p, g in rows:
        if c > 22:
            continue
        stats["autosomal"] += 1
        j = key.get((c, p))
        if j is None or seen[j]:
            continue
        seen[j] = True
        stats["matched"] += 1
        if not g:
            continue
        a1, a2 = "ACGT"[arrays["snp_a1"][j]], "ACGT"[arrays["snp_a2"][j]]
        if set(g) <= {a1, a2}:
            dose[j] = sum(x == a1 for x in g)
            stats["called"] += 1
        elif {COMPLEMENT[x] for x in g} <= {a1, a2}:
            flipped_dose[j] = sum(COMPLEMENT[x] == a1 for x in g)
            stats["flipped"] += 1
        else:
            stats["mismatched"] += 1
    stats["strand"] = "forward"
    if stats["flipped"] > 0.5 * (stats["called"] + stats["flipped"]):
        stats["strand"], dose, stats["called"] = "reverse", flipped_dose, stats["flipped"]
    return dose, stats


def project(meta, arrays, name, dose):
    v = meta["views"][name]
    K, M, B = meta["n_pcs"], meta["n_snps"], meta["jackknife_blocks"]
    W = arrays[f"{name}_W"].astype(np.float64) * np.array(v["W_scale"])
    p = arrays[f"{name}_p"].astype(np.float64)
    ok = (dose >= 0) & (p >= 0)
    j = np.flatnonzero(ok)
    x = (dose[j] - 2 * p[j]) / np.sqrt(2 * p[j] * (1 - p[j]))
    Wo = W[j]
    t = np.linalg.solve(Wo.T @ Wo, Wo.T @ x)
    blocks = (j * B) // M
    reps = []
    for b in range(B):
        k = blocks != b
        reps.append(np.linalg.solve(Wo[k].T @ Wo[k], Wo[k].T @ x[k]))
    reps = np.array(reps)
    cov = (B - 1) / B * ((reps - reps.mean(0)).T @ (reps - reps.mean(0)))
    return t, cov, int(ok.sum())


def nearest(meta, name, t, n=12):
    v = meta["views"][name]
    rows = []
    for pop in v["populations"]:
        d = float(np.linalg.norm(t - np.array(v["centroids"][pop])))
        spread = v["spread"][pop]
        rows.append({"pop": pop, "d": d, "typical": float(np.searchsorted(spread, d, side="right") / len(spread))})
    return sorted(rows, key=lambda r: r["d"])[:n]


def components(meta, arrays, dose, name="source_F"):
    F = (arrays[name].astype(np.float64) + 0.5) / 65536
    M, B = meta["n_snps"], meta["jackknife_blocks"]
    obs = np.flatnonzero(dose >= 0)
    q = em_batch(dose[obs][None, :], F[obs])[0]
    blocks = (obs * B) // M
    reps = np.array([em_batch(dose[obs[blocks != b]][None, :], F[obs[blocks != b]], q[None, :], 60, 1e-6)[0]
                     for b in range(B)])
    se = np.sqrt((B - 1) / B * ((reps - reps.mean(0)) ** 2).sum(0))
    return q, se


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("model")
    ap.add_argument("raw")
    ap.add_argument("--json")
    args = ap.parse_args()
    meta, arrays = load(args.model)
    rows, info = rawfile.parse(rawfile.open_text(args.raw))
    dose, stats = match(meta, arrays, rows)
    out = {"stats": stats, "views": {}}
    print("match:", stats)
    names = {p["id"]: p["en"] for p in meta["populations"]}
    for name in meta["views"]:
        t, cov, used = project(meta, arrays, name, dose)
        near = nearest(meta, name, t)
        out["views"][name] = {"t": t.tolist(), "cov": cov.ravel().tolist(), "used": used, "nearest": near}
        print(f"\n{name}: SNPs used {used}, PC1-2 = {t[0]:.4f} ± {np.sqrt(cov[0, 0]):.4f}, {t[1]:.4f} ± {np.sqrt(cov[1, 1]):.4f}")
        for r in near[:8]:
            print(f"   {names[r['pop']]:40} d={r['d']:.4f}  typical={r['typical']:.2f}")
    q, se = components(meta, arrays, dose)
    out["components"] = {"q": q.tolist(), "se": se.tolist()}
    print("\ncomponents:")
    for s, a, e in zip(meta["sources"], q, se):
        print(f"   {meta['sources'][s]['en']:28} {a:7.2%} ± {1.96 * e:.2%}")
    if "anc_source_F" in arrays:
        qa, sa = components(meta, arrays, dose, "anc_source_F")
        out["ancient"] = {"q": qa.tolist(), "se": sa.tolist()}
        print("\nancient sources:")
        for s, a, e in zip(meta["ancient_sources"]["order"], qa, sa):
            print(f"   {meta['ancient_sources']['sources'][s]['en']:30} {a:7.2%} ± {1.96 * e:.2%}")
    if args.json:
        Path(args.json).write_text(json.dumps(out))


if __name__ == "__main__":
    main()
