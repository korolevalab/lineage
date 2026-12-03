"""Build the reference model the browser app projects a raw DNA file onto.

    python3 -I pipeline/build_model.py --aadr data/ref/aadr/v66.p1_HO.aadr.patch.PUB \
        --chip data/raw/MyHeritage_raw_dna_data.csv --out app/model

The chip file only supplies SNP positions (the content of the genotyping array), so
the model works with files from the same chip family. Steps:

1. present-day AADR individuals of the configured populations, deduplicated;
2. autosomal Human Origins SNPs present on the chip, outside long-range LD regions;
   SNP and individual QC, then LD pruning;
3. per map view: PCA on a balanced fit set; every reference individual gets an
   out-of-sample coordinate (5-fold cross-fitting for fit members, plain projection
   for the rest), exactly as a user's file is projected;
4. supervised ancestry components from pooled source populations, estimated for every
   reference individual with the same EM as in the app (leave-one-out for sources);
5. validation: how often a reference individual's nearest population centroid is its
   own population and region.
"""

import argparse
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import aadr  # noqa: E402
import config  # noqa: E402
import rawfile  # noqa: E402
from mixture import em_batch, source_freqs  # noqa: E402

RNG = np.random.default_rng(20261126)
LOG_T0 = time.time()


def log(*a):
    print(f"[{time.time() - LOG_T0:6.0f}s]", *a, flush=True)


# ---------------------------------------------------------------- selection

def select_individuals(prefix):
    anno = aadr.read_anno(prefix.replace(".patch", "") + ".anno")
    ind = aadr.read_ind(prefix + ".ind")
    row_of = {gid: i for i, (gid, _s, _g) in enumerate(ind)}
    chosen = {}
    for a in anno:
        gid, grp = a["genetic_id"], a["group"]
        if a["date_bp"].strip() != "0" or grp not in config.POPULATIONS:
            continue
        kind = gid.rsplit(".", 1)[-1]
        if kind not in ("HO", "DG") or not a["assessment"].startswith(("Pass", "PROVISIONAL_PASS", "MERGE_PASS")):
            continue
        if gid not in row_of:
            continue
        prev = chosen.get(a["individual_id"])
        if prev is None or (prev["kind"] == "DG" and kind == "HO"):
            chosen[a["individual_id"]] = {"gid": gid, "row": row_of[gid], "pop": grp, "kind": kind,
                                          "lat": a["lat"], "lon": a["lon"]}
    people = sorted(chosen.values(), key=lambda p: p["row"])
    log(f"selected {len(people)} present-day individuals in {len(Counter(p['pop'] for p in people))} populations")
    return people


def select_snps(snps, chip_path):
    rows, info = rawfile.parse(rawfile.open_text(chip_path))
    if info["build"] not in (None, 37):
        raise SystemExit("chip file must be GRCh37")
    chip = {(c, p) for c, p, _g in rows if c <= 22}
    keep = np.array([(int(c), int(p)) in chip for c, p in zip(snps.chrom, snps.pos)])
    keep &= snps.chrom <= 22
    for c, lo, hi in config.LONG_LD:
        keep &= ~((snps.chrom == c) & (snps.pos >= lo) & (snps.pos <= hi))
    idx = np.flatnonzero(keep)
    log(f"HO autosomal SNPs on the chip outside long-range LD: {len(idx)}")
    return idx


# ---------------------------------------------------------------- QC and LD

def qc(G, people, snp_idx, max_ind_miss=0.05, max_snp_miss=0.05, min_maf=0.01):
    miss_ind = (G < 0).mean(1)
    ok_ind = miss_ind <= max_ind_miss
    log(f"individuals dropped for missingness > {max_ind_miss:.0%}: {int((~ok_ind).sum())}")
    G = G[ok_ind]
    people = [p for p, k in zip(people, ok_ind) if k]
    miss_snp = (G < 0).mean(0)
    obs = G >= 0
    p = np.where(obs, G, 0).sum(0) / np.maximum(2 * obs.sum(0), 1)
    maf = np.minimum(p, 1 - p)
    ok_snp = (miss_snp <= max_snp_miss) & (maf >= min_maf)
    log(f"SNPs dropped: missingness {int((miss_snp > max_snp_miss).sum())}, MAF {int((maf < min_maf).sum())}")
    return G[:, ok_snp], people, snp_idx[ok_snp]


def standardize(G, p):
    """(g - 2p) / sqrt(2p(1-p)), missing -> 0. Float32."""
    sd = np.sqrt(2 * p * (1 - p))
    X = (G.astype(np.float32) - (2 * p).astype(np.float32)) / sd.astype(np.float32)
    X[G < 0] = 0
    return X


def allele_freq(G):
    obs = G >= 0
    return np.where(obs, G, 0).sum(0) / np.maximum(2 * obs.sum(0), 1)


def ld_prune(G, chrom, window=50, step=10, r2_max=0.2):
    """Greedy pairwise pruning like plink --indep-pairwise window step r2."""
    p = allele_freq(G)
    X = standardize(G, np.clip(p, 1e-3, 1 - 1e-3))
    X /= np.maximum(np.linalg.norm(X, axis=0), 1e-9)
    keep = np.ones(G.shape[1], bool)
    maf = np.minimum(p, 1 - p)
    for c in np.unique(chrom):
        cols = np.flatnonzero(chrom == c)
        for start in range(0, len(cols), step):
            w = cols[start:start + window]
            w = w[keep[w]]
            if len(w) < 2:
                continue
            R2 = (X[:, w].T @ X[:, w]) ** 2
            np.fill_diagonal(R2, 0)
            while True:
                i, j = np.unravel_index(np.argmax(R2), R2.shape)
                if R2[i, j] <= r2_max:
                    break
                drop = i if maf[w[i]] < maf[w[j]] else j
                keep[w[drop]] = False
                R2[drop, :] = 0
                R2[:, drop] = 0
    log(f"LD pruning (r2 > {r2_max} in {window}-SNP windows) removed {int((~keep).sum())}, kept {int(keep.sum())}")
    return keep


# ---------------------------------------------------------------- PCA

def lsq_project(X, observed, W):
    """Least-squares PC coordinates of rows of X using only observed SNPs (smartpca lsqproject)."""
    A_full = W.T @ W
    T = np.empty((X.shape[0], W.shape[1]))
    B = X @ W  # missing entries of X are 0, so they drop out of b
    for i in range(X.shape[0]):
        miss = ~observed[i]
        A = A_full - (W[miss].T @ W[miss] if miss.any() else 0)
        T[i] = np.linalg.solve(A, B[i])
    return T


def pca(X, k):
    gram = X @ X.T
    vals, vecs = np.linalg.eigh(gram.astype(np.float64))
    order = np.argsort(vals)[::-1][:k]
    vals, U = vals[order], vecs[:, order]
    s = np.sqrt(vals)
    W = (X.T @ U) / s  # m x k, orthonormal columns
    return W.astype(np.float64), U * s, vals, float(np.trace(gram))


def procrustes(A, B):
    """Orthogonal R minimising ||A R - B||."""
    u, _s, vt = np.linalg.svd(A.T @ B)
    return u @ vt


def build_view(name, spec, G, people, k):
    fit_regions, show_regions = set(spec["fit"]), set(spec["show"])
    region = [config.POPULATIONS[p["pop"]][0] for p in people]
    by_pop = defaultdict(list)
    for i, p in enumerate(people):
        if region[i] in fit_regions:
            by_pop[p["pop"]].append(i)
    fit = []
    for pop, members in sorted(by_pop.items()):
        members = list(members)
        RNG.shuffle(members)
        fit.extend(members[: config.FIT_CAP])
    fit = np.array(sorted(fit))
    show = np.array([i for i in range(len(people)) if region[i] in show_regions])

    p = allele_freq(G[fit])
    usable = (p >= 0.01) & (p <= 0.99)
    p = np.where(usable, p, 0.5)
    X_all = standardize(G, p)
    X_all[:, ~usable] = 0
    obs_all = (G >= 0) & usable

    Xf = X_all[fit]
    W, T_fit, vals, total = pca(Xf, k)
    # orient axes like a map: PC1 grows to the east, PC2 to the north
    lat = np.array([float(people[i]["lat"] or 0) if people[i]["lat"] not in ("..", "") else np.nan for i in fit])
    lon = np.array([float(people[i]["lon"] or 0) if people[i]["lon"] not in ("..", "") else np.nan for i in fit])
    for axis, geo in ((0, lon), (1, lat)):
        ok = ~np.isnan(geo)
        if np.corrcoef(T_fit[ok, axis], geo[ok])[0, 1] < 0:
            W[:, axis] *= -1
            T_fit[:, axis] *= -1
    for axis in range(2, k):  # deterministic sign for the rest
        if W[np.argmax(np.abs(W[:, axis])), axis] < 0:
            W[:, axis] *= -1
            T_fit[:, axis] *= -1

    coords = np.full((len(people), k), np.nan)
    # 5-fold cross-fitting for the fit individuals
    folds = np.arange(len(fit)) % 5
    RNG.shuffle(folds)
    gram = (Xf @ Xf.T).astype(np.float64)
    for f in range(5):
        tr, te = np.flatnonzero(folds != f), np.flatnonzero(folds == f)
        vals_f, vecs_f = np.linalg.eigh(gram[np.ix_(tr, tr)])
        order = np.argsort(vals_f)[::-1][:k]
        s_f = np.sqrt(vals_f[order])
        U_f = vecs_f[:, order]
        W_f = (Xf[tr].T @ U_f) / s_f
        R = procrustes(U_f * s_f, T_fit[tr])
        T_te = lsq_project(Xf[te], obs_all[fit[te]], W_f)
        coords[fit[te]] = T_te @ R
    rest = np.setdiff1d(show, fit)
    coords[rest] = lsq_project(X_all[rest], obs_all[rest], W)
    in_sample_sd = T_fit.std(0)
    cross_sd = np.nanstd(coords[fit], 0)
    log(f"view {name}: fit {len(fit)} people, shown {len(show)}, SNPs used {int(usable.sum())}; "
        f"PC1-4 explain {', '.join(f'{v / total:.2%}' for v in vals[:4])}; "
        f"spread of cross-fitted vs in-sample coordinates PC1-4: "
        f"{', '.join(f'{c / s:.2f}' for c, s in zip(cross_sd[:4], in_sample_sd[:4]))}")
    return {"W": W, "p": p, "usable": usable, "coords": coords, "show": show, "fit": fit,
            "explained": (vals / total).tolist()}


# ---------------------------------------------------------------- validation

def nearest_validation(coords, show, people, pops_in_view):
    """Leave-one-out nearest-centroid assignment of every shown reference individual."""
    pop_idx = defaultdict(list)
    for i in show:
        pop_idx[people[i]["pop"]].append(i)
    sums = {p: coords[m].sum(0) for p, m in pop_idx.items()}
    counts = {p: len(m) for p, m in pop_idx.items()}
    names = sorted(pop_idx)
    result, spread = {}, {}
    for pop in names:
        hits, region_hits, confusions, dists = 0, 0, Counter(), []
        for i in pop_idx[pop]:
            x = coords[i]
            best, best_d = None, np.inf
            for q in names:
                n = counts[q] - (q == pop)
                if n <= 0:
                    continue
                c = (sums[q] - (x if q == pop else 0)) / n
                d = np.linalg.norm(x - c)
                if q == pop:
                    dists.append(d)
                if d < best_d:
                    best, best_d = q, d
            hits += best == pop
            region_hits += config.POPULATIONS[best][0] == config.POPULATIONS[pop][0]
            if best != pop:
                confusions[best] += 1
        n = len(pop_idx[pop])
        result[pop] = {"own": hits / n, "region": region_hits / n,
                       "confused_with": confusions.most_common(1)[0][0] if confusions else None}
        spread[pop] = sorted(float(d) for d in dists)
    return result, spread


# ---------------------------------------------------------------- export

def pack(arrays, out):
    blob, index, offset = bytearray(), {}, 0
    for name, arr in arrays.items():
        arr = np.ascontiguousarray(arr)
        pad = (-offset) % 8
        blob += b"\0" * pad
        offset += pad
        data = arr.tobytes()
        index[name] = {"offset": offset, "dtype": str(arr.dtype), "shape": list(arr.shape)}
        blob += data
        offset += len(data)
    (out / "model.bin").write_bytes(bytes(blob))
    return index


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--aadr", required=True)
    ap.add_argument("--chip", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    snps = aadr.read_snp(args.aadr + ".snp")
    tg = aadr.TGeno(args.aadr + ".geno")
    people = select_individuals(args.aadr)
    snp_idx = select_snps(snps, args.chip)
    G = tg.matrix([p["row"] for p in people], snp_idx)
    log(f"genotype matrix {G.shape}")
    G, people, snp_idx = qc(G, people, snp_idx)

    counts = Counter(p["pop"] for p in people)
    small = sorted(p for p, n in counts.items() if n < 5)
    if small:
        log("populations with fewer than 5 individuals dropped:", ", ".join(small))
        keep = np.array([counts[p["pop"]] >= 5 for p in people])
        G, people = G[keep], [p for p, k in zip(people, keep) if k]

    world_fit = [i for i, p in enumerate(people)]
    keep_snp = ld_prune(G[world_fit], snps.chrom[snp_idx])
    G, snp_idx = G[:, keep_snp], snp_idx[keep_snp]
    log(f"final: {G.shape[0]} individuals, {G.shape[1]} SNPs")

    pops = sorted(Counter(p["pop"] for p in people))
    pop_id = {p: i for i, p in enumerate(pops)}
    arrays = {
        "snp_chrom": snps.chrom[snp_idx].astype(np.uint8),
        "snp_pos": snps.pos[snp_idx].astype(np.uint32),
        "snp_a1": np.array([b"ACGT".index(a.encode()) for a in snps.a1[snp_idx]], np.uint8),
        "snp_a2": np.array([b"ACGT".index(a.encode()) for a in snps.a2[snp_idx]], np.uint8),
        "ref_pop": np.array([pop_id[p["pop"]] for p in people], np.uint16),
    }
    meta = {"aadr": config.AADR_VERSION, "n_snps": int(G.shape[1]), "n_people": len(people),
            "n_pcs": config.N_PCS, "jackknife_blocks": 50, "regions": config.REGIONS,
            "populations": [], "views": {}, "sources": {}}

    view_stats = {}
    for name, spec in config.VIEWS.items():
        v = build_view(name, spec, G, people, config.N_PCS)
        scale = np.abs(v["W"]).max(0) / 32767
        Wq = np.round(v["W"] / scale).astype(np.int16)
        arrays[f"{name}_W"] = Wq
        arrays[f"{name}_p"] = np.where(v["usable"], v["p"], -1).astype(np.float32)
        arrays[f"{name}_show"] = v["show"].astype(np.uint16)
        arrays[f"{name}_coords"] = v["coords"][v["show"]].astype(np.float32)
        pops_in_view = sorted({people[i]["pop"] for i in v["show"]})
        val, spread = nearest_validation(v["coords"], v["show"], people, pops_in_view)
        view_stats[name] = (val, spread)
        meta["views"][name] = {
            "ru": spec["ru"], "en": spec["en"], "W_scale": scale.tolist(), "explained": v["explained"],
            "n_fit": len(v["fit"]), "populations": pops_in_view,
            "centroids": {p: v["coords"][[i for i in v["show"] if people[i]["pop"] == p]].mean(0).round(5).tolist()
                          for p in pops_in_view},
            "validation": val, "spread": {p: [round(d, 5) for d in s] for p, s in spread.items()},
        }
        acc = np.mean([x["own"] for x in val.values()])
        acc_r = np.mean([x["region"] for x in val.values()])
        log(f"view {name}: nearest centroid is own population {acc:.1%}, own region {acc_r:.1%} (mean over populations)")

    # supervised components
    src_names = list(config.SOURCES)
    members = [[i for i, p in enumerate(people) if p["pop"] in config.SOURCES[s]["pops"]] for s in src_names]
    counts_alt, counts_obs = [], []
    for m in members:
        g = G[m]
        obs = g >= 0
        counts_alt.append(np.where(obs, g, 0).sum(0))
        counts_obs.append(2 * obs.sum(0))
    counts_alt, counts_obs = np.array(counts_alt).T, np.array(counts_obs).T  # m x K
    F = source_freqs(counts_alt, counts_obs)
    Fq = np.round(F * 65535).clip(0, 65535).astype(np.uint16)
    Fd = (Fq.astype(np.float64) + 0.5) / 65536
    arrays["source_F"] = Fq
    Q = np.zeros((len(people), len(src_names)))
    source_of = {i: k for k, m in enumerate(members) for i in m}
    plain = [i for i in range(len(people)) if i not in source_of]
    for start in range(0, len(plain), 400):
        b = plain[start:start + 400]
        Q[b] = em_batch(G[b], Fd)
    for i, k in source_of.items():  # leave-one-out: remove the individual from its source
        g = G[i]
        obs = g >= 0
        ca, co = counts_alt.copy(), counts_obs.copy()
        ca[:, k] -= np.where(obs, g, 0)
        co[:, k] -= 2 * obs
        F_loo = (np.round(source_freqs(ca, co) * 65535).clip(0, 65535) + 0.5) / 65536
        Q[i] = em_batch(G[i:i + 1], F_loo)[0]
    arrays["ref_Q"] = np.round(Q * 10000).astype(np.uint16)
    log("components estimated for all reference individuals")
    for s, m in zip(src_names, members):
        meta["sources"][s] = {**config.SOURCES[s], "n": len(m)}

    for p in pops:
        idx = [i for i, q in enumerate(people) if q["pop"] == p]
        region, ru, en = config.POPULATIONS[p]
        meta["populations"].append({
            "id": p, "region": region, "ru": ru, "en": en, "n": len(idx),
            "Q_mean": Q[idx].mean(0).round(4).tolist(),
        })
    index = pack(arrays, out)
    meta["arrays"] = index
    (out / "model.json").write_text(json.dumps(meta, ensure_ascii=False, separators=(",", ":")))
    log(f"model written: model.bin {(out / 'model.bin').stat().st_size / 1e6:.1f} MB, "
        f"model.json {(out / 'model.json').stat().st_size / 1e6:.1f} MB")

    # a readable report for the README
    report = {"views": {n: {p: v for p, v in val.items()} for n, (val, _s) in view_stats.items()},
              "Q_mean": {p["id"]: dict(zip(src_names, p["Q_mean"])) for p in meta["populations"]}}
    (out / "report.json").write_text(json.dumps(report, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
