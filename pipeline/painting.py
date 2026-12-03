"""Chromosome painting with an admixture HMM on unphased genotypes (as in Ancestry_HMM).

    python3 -I pipeline/painting.py --aadr data/ref/aadr/v66.p1_HO.aadr.patch.PUB \
        --chip data/raw/MyHeritage_raw_dna_data.csv --model app/model \
        --target data/raw/MyHeritage_raw_dna_data.csv --out data/derived/painting.json [--validate] [--add-to-model]

Two sources: European (A) and Siberian (B), with allele frequencies pooled from reference
populations. Along each chromosome the hidden state is the number of the two copies with
Siberian ancestry (0, 1, 2). Each copy switches ancestry as in a single admixture pulse
t generations ago with Siberian share alpha: over a genetic distance d it leaves its
state with probability 1 - exp(-t d) and lands on Siberian with probability alpha.
Emissions are binomial in the source frequencies with a small genotype error. alpha and
t are found on a grid by maximum likelihood; the posterior paints each SNP.

Older admixture leaves shorter Siberian pieces, so t is read from their length
distribution. LD-pruned SNPs (the model's set) keep the emissions close to independent.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import aadr  # noqa: E402
import rawfile  # noqa: E402
from analyze import match  # noqa: E402
from pairs import reference  # noqa: E402

SOURCE_A = ["Lithuanian", "Belarusian", "Ukrainian", "Ukrainian_North"]
SOURCE_B = ["Nganasan"]
EPS = 0.01
ALPHAS = np.array([0.002, 0.005, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.1, 0.12, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6])
TIMES = np.unique(np.round(np.geomspace(2, 3000, 36)).astype(int))
GEN_YEARS = 29
RNG = np.random.default_rng(11)


def freqs(G, members):
    g = G[members]
    obs = g >= 0
    c1 = np.where(obs, g, 0).sum(0).astype(float)
    n = 2 * obs.sum(0).astype(float)
    return (c1 + 0.5) / (n + 1)


def emissions(g, pA, pB):
    """P(genotype | k Siberian copies), shape (M, 3); missing genotypes emit 1."""
    E = np.ones((len(g), 3))
    for k, (p, q) in enumerate(((pA, pA), (pA, pB), (pB, pB))):
        P2, P0 = p * q, (1 - p) * (1 - q)
        P1 = 1 - P2 - P0
        for val, P in ((2, P2), (1, P1), (0, P0)):
            m = g == val
            E[m, k] = (1 - EPS) * P[m] + EPS / 3
    return E


def transitions(alpha, t, d):
    """Diploid 3x3 transition matrices for arrays alpha (C,), t (C,) over distance d (scalar)."""
    s = 1 - np.exp(-t * d)
    qab, qba = alpha * s, (1 - alpha) * s          # one copy: A -> B, B -> A
    T = np.empty((len(alpha), 3, 3))
    T[:, 0, 0], T[:, 0, 1], T[:, 0, 2] = (1 - qab) ** 2, 2 * qab * (1 - qab), qab ** 2
    stay_b = 1 - qba
    T[:, 2, 2], T[:, 2, 1], T[:, 2, 0] = stay_b ** 2, 2 * stay_b * qba, qba ** 2
    # one A copy and one B copy: j = X + Y, X ~ Bern(qab), Y ~ Bern(stay_b)
    T[:, 1, 0] = (1 - qab) * (1 - stay_b)
    T[:, 1, 2] = qab * stay_b
    T[:, 1, 1] = 1 - T[:, 1, 0] - T[:, 1, 2]
    return T


def forward_loglik(E, gpos, chrom, alpha, t):
    """Log-likelihood for every (alpha, t) pair at once."""
    C = len(alpha)
    total = np.zeros(C)
    for c in np.unique(chrom):
        idx = np.flatnonzero(chrom == c)
        init = np.stack([(1 - alpha) ** 2, 2 * alpha * (1 - alpha), alpha ** 2], 1)
        f = init * E[idx[0]]
        s = f.sum(1)
        total += np.log(s)
        f /= s[:, None]
        for a, b in zip(idx[:-1], idx[1:]):
            T = transitions(alpha, t, max(gpos[b] - gpos[a], 0.0))
            f = np.einsum("ci,cij->cj", f, T) * E[b]
            s = f.sum(1)
            total += np.log(s)
            f /= s[:, None]
    return total


def posterior(E, gpos, chrom, alpha, t):
    """Posterior P(k | data) per SNP for one (alpha, t)."""
    M = len(E)
    post = np.zeros((M, 3))
    a1, t1 = np.array([alpha]), np.array([t])
    for c in np.unique(chrom):
        idx = np.flatnonzero(chrom == c)
        n = len(idx)
        Ts = [transitions(a1, t1, max(gpos[idx[i + 1]] - gpos[idx[i]], 0.0))[0] for i in range(n - 1)]
        F = np.zeros((n, 3))
        F[0] = np.array([(1 - alpha) ** 2, 2 * alpha * (1 - alpha), alpha ** 2]) * E[idx[0]]
        F[0] /= F[0].sum()
        for i in range(1, n):
            F[i] = (F[i - 1] @ Ts[i - 1]) * E[idx[i]]
            F[i] /= F[i].sum()
        Bk = np.ones(3)
        post[idx[-1]] = F[-1]
        for i in range(n - 2, -1, -1):
            Bk = Ts[i] @ (E[idx[i + 1]] * Bk)
            Bk /= Bk.sum()
            p = F[i] * Bk
            post[idx[i]] = p / p.sum()
    return post


def fit(g, pA, pB, gpos, chrom):
    E = emissions(g, pA, pB)
    aa, tt = np.meshgrid(ALPHAS, TIMES, indexing="ij")
    ll = forward_loglik(E, gpos, chrom, aa.ravel().astype(float), tt.ravel().astype(float)).reshape(aa.shape)
    i, j = np.unravel_index(np.argmax(ll), ll.shape)
    prof_t = ll.max(0)                               # profile over alpha
    ok = TIMES[prof_t >= prof_t.max() - 1.92]        # ~95% profile interval
    return {"alpha": float(ALPHAS[i]), "t": int(TIMES[j]), "t_lo": int(ok.min()), "t_hi": int(ok.max()),
            "ll": float(ll[i, j]), "ll_no_admixture": float(ll[0].max())}, E


def segments(post, gpos, chrom, pos, threshold=0.5):
    """Runs of SNPs where at least one copy is Siberian with posterior > threshold."""
    sib = post[:, 1] + post[:, 2] > threshold
    out = []
    for c in np.unique(chrom):
        idx = np.flatnonzero(chrom == c)
        run = None
        for i in idx:
            if sib[i] and run is None:
                run = i
            if (not sib[i] or i == idx[-1]) and run is not None:
                end = i if sib[i] else i - 1
                if end > run:
                    out.append({"chrom": int(c), "start": int(pos[run]), "end": int(pos[end]),
                                "cM": round(100 * (gpos[end] - gpos[run]), 2), "snps": int(end - run + 1),
                                "copies": round(float((post[run:end + 1, 1] + 2 * post[run:end + 1, 2]).mean()), 2)})
                run = None
    return out


def simulate(G, e_idx, n_idx, alpha, t, gpos, chrom):
    """Mosaic genome: two copies whose ancestry follows the pulse model; alleles drawn
    from a European person (A pieces) or a Nganasan person (B pieces)."""
    M = G.shape[1]
    geno = np.zeros(M, int)
    miss = np.zeros(M, bool)
    for _copy in range(2):
        anc = np.zeros(M, bool)
        for c in np.unique(chrom):
            idx = np.flatnonzero(chrom == c)
            state = RNG.random() < alpha
            pos, end = gpos[idx[0]], gpos[idx[-1]]
            k = 0
            while True:
                nxt = pos + RNG.exponential(1 / t)
                upto = idx[k:][gpos[idx[k:]] < min(nxt, end + 1)]
                anc[upto] = state
                k += len(upto)
                if nxt > end or k >= len(idx):
                    break
                pos = nxt
                state = RNG.random() < alpha
        for src, mask in ((e_idx, ~anc), (n_idx, anc)):
            g = G[src].astype(int)
            allele = (RNG.random(M) < g / 2).astype(int)
            miss |= mask & (g < 0)
            geno[mask] += allele[mask]
    geno[miss] = -1
    return geno.astype(np.int8)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--aadr", required=True)
    ap.add_argument("--chip", required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--target", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--add-to-model", action="store_true", help="store sources, map and validation in the app model")
    args = ap.parse_args()
    meta, arrays, G, people = reference(args.aadr, args.chip, args.model)
    snps = aadr.read_snp(args.aadr + ".snp")
    key = {(int(c), int(p)): j for j, (c, p) in enumerate(zip(snps.chrom, snps.pos))}
    with open(args.aadr + ".snp") as f:
        gmap = [float(line.split()[2]) for line in f]
    chrom = arrays["snp_chrom"].astype(int)
    pos = arrays["snp_pos"].astype(int)
    gpos = np.array([gmap[key[(c, p)]] for c, p in zip(chrom, pos)])
    pop_of = np.array([p["pop"] for p in people])
    A = list(np.flatnonzero(np.isin(pop_of, SOURCE_A)))
    B = list(np.flatnonzero(np.isin(pop_of, SOURCE_B)))
    pA, pB = freqs(G, A), freqs(G, B)
    print(f"sources: European {len(A)} people, Siberian {len(B)} people; {len(pos)} SNPs, {gpos.ptp() if False else ''}", flush=True)

    rows, _info = rawfile.parse(rawfile.open_text(args.target))
    g, _stats = match(meta, arrays, rows)
    res, E = fit(g, pA, pB, gpos, chrom)
    post = posterior(E, gpos, chrom, res["alpha"], res["t"])
    seg = segments(post, gpos, chrom, pos)
    res["siberian_share_posterior"] = float((post[:, 1] + 2 * post[:, 2]).mean() / 2)
    res["segments"] = seg
    print(f"you: alpha {res['alpha']:.3f}, t {res['t']} generations (95% {res['t_lo']}–{res['t_hi']}), "
          f"≈ {res['t'] * GEN_YEARS} years; logL gain over no admixture {res['ll'] - res['ll_no_admixture']:.1f}; "
          f"{len(seg)} Siberian pieces, median {np.median([s['cM'] for s in seg]) if seg else 0:.1f} cM, longest {max([s['cM'] for s in seg], default=0):.1f} cM", flush=True)
    out = {"you": res, "posterior": np.round(post[:, 1] + 2 * post[:, 2], 3).tolist()}

    if args.validate:
        val = {"populations": {}, "simulations": []}
        for p in ["Lithuanian", "French", "Russian", "Mordovian", "Finnish", "FIN", "Karelian", "Tatar_Mishar", "Tatar_Kazan", "Chuvash", "Bashkir", "Udmurt", "Kazakh"]:
            members = list(np.flatnonzero(pop_of == p))[:8]
            fits = []
            for i in members:
                pa = freqs(G, [m for m in A if m != i]) if i in A else pA
                r, _E = fit(G[i], pa, pB, gpos, chrom)
                fits.append(r)
            ts = [r["t"] for r in fits]
            al = [r["alpha"] for r in fits]
            val["populations"][p] = {"t_median": float(np.median(ts)), "alpha_median": float(np.median(al)), "n": len(fits),
                                     "t_all": ts, "alpha_all": al}
            print(f"   {p:14} n={len(fits):2}  alpha median {np.median(al):.3f}  t median {np.median(ts):6.0f} gen (≈ {np.median(ts) * GEN_YEARS:6.0f} years)  t range {min(ts)}–{max(ts)}", flush=True)
        europeans = [i for i in np.flatnonzero(pop_of == "Belarusian")]
        for alpha in (0.05, 0.15):
            for t in (10, 30, 100):
                rec = []
                for _ in range(4):
                    e_i, n_i = RNG.choice(europeans), RNG.choice(B)
                    gs = simulate(G, e_i, n_i, alpha, t, gpos, chrom)
                    r, _E = fit(gs, freqs(G, [m for m in A if m != e_i]), freqs(G, [m for m in B if m != n_i]), gpos, chrom)
                    rec.append((r["alpha"], r["t"]))
                val["simulations"].append({"alpha": alpha, "t": t, "recovered": rec})
                print(f"   simulated alpha {alpha}, t {t:3}: recovered " + ", ".join(f"({a:.2f}, {tt})" for a, tt in rec), flush=True)
        out["validation"] = val
    Path(args.out).write_text(json.dumps(out))
    if args.add_to_model:
        from analyze import load as load_model
        from build_model import pack
        prev = json.loads(Path(args.out).read_text()) if not args.validate else out
        meta2, arrays2 = load_model(args.model)
        out_arrays = {n: arrays2[n] for n in meta2["arrays"]}
        out_arrays["paint_pA"] = np.round(pA * 65535).clip(0, 65535).astype(np.uint16)
        out_arrays["paint_pB"] = np.round(pB * 65535).clip(0, 65535).astype(np.uint16)
        out_arrays["snp_gpos"] = gpos.astype(np.float64)
        validation = (out.get("validation") or {}).get("populations") or meta2.get("paint", {}).get("validation", {})
        meta2["paint"] = {"sources": {"A": SOURCE_A, "B": SOURCE_B}, "times": TIMES.tolist(), "alphas": ALPHAS.tolist(),
                          "eps": EPS, "gen_years": GEN_YEARS,
                          "validation": {k: {"alpha": v["alpha_median"], "t": v["t_median"], "n": v["n"]} for k, v in validation.items()}}
        meta2["arrays"] = pack(out_arrays, Path(args.model))
        (Path(args.model) / "model.json").write_text(json.dumps(meta2, ensure_ascii=False, separators=(",", ":")))
        print("painting added to the model")


if __name__ == "__main__":
    main()
