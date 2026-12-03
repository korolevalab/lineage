"""Two-population mixture models for one genome, with calibration on reference people.

    python3 -I pipeline/pairs.py --aadr data/ref/aadr/v66.p1_HO.aadr.patch.PUB \
        --chip data/raw/MyHeritage_raw_dna_data.csv --model app/model \
        --target data/raw/MyHeritage_raw_dna_data.csv --out data/derived/pairs.json

For a target genome and a base population A (Russian) the script fits, for every second
population X, the genome as a mixture a * A + (1 - a) * X by maximum likelihood and
compares the fits. Two things keep the comparison fair. Every X is represented by the
same number of people (N_SUB, resampled many times), because a population with more
reference people has less noisy allele frequencies and otherwise wins for that reason
alone. And the genotype probabilities integrate over the uncertainty of each frequency
(beta-binomial predictive with a Jeffreys prior) instead of plugging the estimate in.
Differences between two models get a standard error from a block jackknife over the
per-SNP log-likelihood differences.

Calibration answers two questions: what real reference people of a population look like
under the same models (their own population left out of the frequencies), and whether a
synthetic genome with one quarter from a second population is detected.
"""

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import aadr  # noqa: E402
import build_model as bm  # noqa: E402
import config  # noqa: E402
import rawfile  # noqa: E402
from analyze import load, match  # noqa: E402

RNG = np.random.default_rng(7)
B = 50
N_SUB = 9


def reference(prefix, chip, model_dir):
    meta, arrays = load(model_dir)
    snps = aadr.read_snp(prefix + ".snp")
    tg = aadr.TGeno(prefix + ".geno")
    people = bm.select_individuals(prefix)
    idx = bm.select_snps(snps, chip)
    G = tg.matrix([p["row"] for p in people], idx)
    G, people, idx = bm.qc(G, people, idx)
    counts = Counter(p["pop"] for p in people)
    keep = np.array([counts[p["pop"]] >= 5 for p in people])
    G, people = G[keep], [p for p, k in zip(people, keep) if k]
    model_key = {(int(c), int(p)) for c, p in zip(arrays["snp_chrom"], arrays["snp_pos"])}
    cols = np.array([(int(snps.chrom[i]), int(snps.pos[i])) in model_key for i in idx])
    G = G[:, cols]
    assert G.shape == (meta["n_people"], meta["n_snps"]), G.shape
    return meta, arrays, G, people


def freqs(G, members):
    g = G[members]
    obs = g >= 0
    c1 = np.where(obs, g, 0).sum(0).astype(float)
    n = 2 * obs.sum(0).astype(float)
    return c1, n


def to_f(c1, n):
    return (c1 + 0.5) / (n + 1.0)


def source(c1, n):
    """Posterior mean and variance of an allele frequency, Beta(c1 + 1/2, n - c1 + 1/2)."""
    mu = (c1 + 0.5) / (n + 1.0)
    return mu, mu * (1 - mu) / (n + 2.0)


def per_snp_ll(g, S, T=None, a=1.0):
    """Predictive log-probability of each genotype under a * S + (1 - a) * T."""
    muA, vA = S
    if T is None:
        Ep, Ep2 = muA, muA ** 2 + vA
    else:
        muB, vB = T
        Ep = a * muA + (1 - a) * muB
        Ep2 = a * a * (muA ** 2 + vA) + 2 * a * (1 - a) * muA * muB + (1 - a) ** 2 * (muB ** 2 + vB)
    P2 = np.clip(Ep2, 1e-9, 1)
    P0 = np.clip(1 - 2 * Ep + Ep2, 1e-9, 1)
    P1 = np.clip(2 * (Ep - Ep2), 1e-9, 1)
    return np.select([g == 2, g == 1, g == 0], [np.log(P2), np.log(P1), np.log(P0)], 0.0)


def fit_pair(g, S, T, iters=32):
    """MLE of a in [0, 1] by golden-section search; returns (a, per-SNP log-likelihoods)."""
    lo, hi = 0.0, 1.0
    phi = (np.sqrt(5) - 1) / 2
    f = lambda a: per_snp_ll(g, S, T, a).sum()  # noqa: E731
    x1, x2 = hi - phi * (hi - lo), lo + phi * (hi - lo)
    f1, f2 = f(x1), f(x2)
    for _ in range(iters):
        if f1 < f2:
            lo, x1, f1 = x1, x2, f2
            x2 = lo + phi * (hi - lo)
            f2 = f(x2)
        else:
            hi, x2, f2 = x2, x1, f1
            x1 = hi - phi * (hi - lo)
            f1 = f(x1)
    best = max([(f(0.0), 0.0), (f(1.0), 1.0), (f((lo + hi) / 2), (lo + hi) / 2)])
    return best[1], per_snp_ll(g, S, T, best[1])


def jackknife(d):
    """Sum of per-SNP values and its block-jackknife SE."""
    M = len(d)
    blocks = (np.arange(M) * B) // M
    tot = d.sum()
    loo = np.array([tot - d[blocks == b].sum() for b in range(B)])
    return float(tot), float(np.sqrt((B - 1) / B * ((loo - loo.mean()) ** 2).sum()))


def counts_of(G, members):
    g = G[members]
    obs = g >= 0
    return np.where(obs, g, 0).sum(0).astype(float), 2 * obs.sum(0).astype(float)


def score_X(g, S_base, G, members_X, n_rep, exclude=()):
    """Mean over resamples of N_SUB people from X: share of X and per-SNP log-likelihoods."""
    pool = np.array([m for m in members_X if m not in set(exclude)])
    shares, lls = [], []
    for _ in range(n_rep):
        sub = RNG.choice(pool, N_SUB, replace=False)
        a, ll = fit_pair(g, S_base, source(*counts_of(G, sub)))
        shares.append(1 - a)
        lls.append(ll)
    return float(np.mean(shares)), np.mean(lls, axis=0)


def synth(G, a_idx, b_idx, c_idx):
    """Genome whose alleles come one from person a and the other from b or c with equal
    odds: expected 3/4 from a's and b's population and 1/4 from c's (SNPs unlinked)."""
    def draw(i):
        g = G[i].astype(int)
        allele = (RNG.random(g.shape) < g / 2).astype(int)
        allele[g < 0] = -1
        return allele
    x, y, z = draw(a_idx), draw(b_idx), draw(c_idx)
    second = np.where(RNG.random(x.shape) < 0.5, y, z)
    out = x + second
    out[(x < 0) | (second < 0)] = -1
    return out.astype(np.int8)


BASE = "Russian"
CANDIDATES = ["Mordovian", "Tatar_Kazan", "Tatar_Mishar", "Chuvash", "Udmurt", "Komi_Zyrian", "Bashkir",
              "Tatar_Astrakhan", "Kazakh", "Nogai_Stavropol", "Karelian", "Veps", "FIN", "Estonian",
              "Lithuanian", "Belarusian", "Ukrainian", "Hungarian", "Adygei", "Tatar_Siberian"]


def ranking(g, G, members, base_members, n_rep, exclude=()):
    S_base = source(*counts_of(G, [m for m in base_members if m not in set(exclude)]))
    base_ll = per_snp_ll(g, S_base)
    out = {}
    for X in CANDIDATES:
        share, ll = score_X(g, S_base, G, members[X], n_rep, exclude)
        out[X] = {"share": share, "ll": ll, "gain": float((ll - base_ll).sum())}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--aadr", required=True)
    ap.add_argument("--chip", required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--target", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-sim", type=int, default=15)
    args = ap.parse_args()

    meta, arrays, G, people = reference(args.aadr, args.chip, args.model)
    pop_of = np.array([p["pop"] for p in people])
    members = {p: list(np.flatnonzero(pop_of == p)) for p in CANDIDATES + [BASE]}
    name = {p["id"]: p["ru"] for p in meta["populations"]}

    rows, _info = rawfile.parse(rawfile.open_text(args.target))
    g, stats = match(meta, arrays, rows)
    print(f"target: {stats['called']} SNPs; every second population is represented by {N_SUB} people", flush=True)
    res = ranking(g, G, members, members[BASE], 40)
    order = sorted(CANDIDATES, key=lambda X: -res[X]["gain"])
    best = order[0]
    print(f"\n{name[BASE]} + X, gain in log-likelihood over {name[BASE]} alone, and difference from the best model:")
    table = []
    for X in order:
        d, se = jackknife(res[best]["ll"] - res[X]["ll"])
        table.append({"X": X, "share": res[X]["share"], "gain": res[X]["gain"], "behind_best": d, "se": se})
        print(f"   + {name[X]:28} share {res[X]['share']:5.1%}   gain {res[X]['gain']:6.1f}   behind best {d:6.1f} ± {se:4.1f}")

    # calibration on reference Russians: their own genome left out of the Russian frequencies
    calib = {"russians": [], "sim": {}}
    for i in members[BASE]:
        r = ranking(G[i], G, members, members[BASE], 4, exclude=[i])
        top = max(CANDIDATES, key=lambda X: r[X]["gain"])
        calib["russians"].append({"best": top, "share": r[top]["share"], "gain": r[top]["gain"],
                                  "gain_tatar": r["Tatar_Kazan"]["gain"], "share_tatar": r["Tatar_Kazan"]["share"]})
    cr = calib["russians"]
    print(f"\nreference Russians (n={len(cr)}): best second population {Counter(c['best'] for c in cr).most_common(5)}")
    print(f"   best gain: median {np.median([c['gain'] for c in cr]):.1f}, 90th pct {np.quantile([c['gain'] for c in cr], .9):.1f}")
    print(f"   Kazan Tatar share: median {np.median([c['share_tatar'] for c in cr]):.1%}, 90th pct {np.quantile([c['share_tatar'] for c in cr], .9):.1%}")

    for X in ["Tatar_Kazan", "Tatar_Mishar", "Chuvash", "Mordovian", "Bashkir"]:
        out = []
        for _ in range(args.n_sim):
            r1, r2 = RNG.choice(members[BASE], 2, replace=False)
            x = RNG.choice(members[X])
            gs = synth(G, r1, r2, x)
            r = ranking(gs, G, members, members[BASE], 4, exclude=[r1, r2, x])
            ordr = sorted(CANDIDATES, key=lambda Y: -r[Y]["gain"])
            out.append({"best": ordr[0], "rank_true": ordr.index(X) + 1, "share_true": r[X]["share"],
                        "share_tatar": r["Tatar_Kazan"]["share"], "gain_best": r[ordr[0]]["gain"]})
        calib["sim"][X] = out
        picks = Counter(o["best"] for o in out)
        print(f"   synthetic 3/4 {name[BASE]} + 1/4 {name[X]}: picked first {picks[X]}/{len(out)}, top 3 "
              f"{sum(o['rank_true'] <= 3 for o in out)}/{len(out)}, share median {np.median([o['share_true'] for o in out]):.1%}, "
              f"Kazan Tatar share median {np.median([o['share_tatar'] for o in out]):.1%}; picks {picks.most_common(3)}", flush=True)

    Path(args.out).write_text(json.dumps({"n_sub": N_SUB, "table": table, "calibration": calib},
                                         ensure_ascii=False, default=float))


if __name__ == "__main__":
    main()
