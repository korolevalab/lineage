"""qpAdm-style admixture models of one genome with ancient sources (AADR 1240k).

    python3 -I pipeline/qpadm.py --aadr data/ref/aadr/v66.p1_1240K.aadr.patch.PUB \
        --target data/raw/MyHeritage_raw_dna_data.csv --out data/derived/qpadm.json

The 1240k genotype file is 7 GB, but it is transposed: one record per individual. The
script downloads only the records of the individuals it needs, with HTTP range
requests, and caches them under data/ref/aadr/rows1240k/.

Method. For a target T, sources S_1..S_k and outgroups R_0..R_m, if T = sum_i w_i S_i
then f4(T, S_1; R_0, R_j) = sum_{i>1} w_i f4(S_i, S_1; R_0, R_j) for every j. The
weights are the generalised least squares solution of these m equations; the
covariance of the residuals comes from a block jackknife over the genome, and the
residual chi-square with m - (k - 1) degrees of freedom tests whether the model fits
(qpAdm's feasibility test, assuming the sources are not themselves degenerate).
f4-statistics are averaged over SNPs where every population of the model has data.
Pseudo-haploid ancient individuals contribute one allele per SNP.
"""

import argparse
import json
import math
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import aadr  # noqa: E402
import rawfile  # noqa: E402

DATAFILE = "https://dataverse.harvard.edu/api/access/datafile/13994829"  # v66.p1_1240K.aadr.patch.PUB.geno
N_BLOCKS = 100
CAP = 30

POPS = {
    # sources
    "WHG": ["France_Mesolithic", "England_Mesolithic", "Luxembourg_Loschbour_Mesolithic"],
    "EHG": ["Russia_Karelia_Mesolithic", "Russia_Karelia_Mesolithic_HG", "Russia_Samara_EN_Mesolithic", "Russia_Vologda_Mesolithic"],
    "Anatolia_N": ["Turkey_N"],
    "Yamnaya_Samara": ["Russia_Samara_EBA_Yamnaya"],
    "CHG": ["Georgia_KotiasKlde_Mesolithic", "Georgia_Satsurblia_LateUP"],
    "Baikal_EN": ["Russia_Irkutsk_EN"],
    # outgroups
    "Mbuti": ["Mbuti"],
    "UstIshim": ["Russia_UstIshim_IUP"],
    "Kostenki": ["Russia_Kostenki_UP"],
    "ANE": ["Russia_YanaRiver_UP"],
    "Han": ["Han"],
    "Papuan": ["Papuan"],
    "Karitiana": ["Karitiana"],
    "Natufian": ["Israel_Natufian"],
    "Iran_N": ["Iran_GanjDareh_N"],
    "Iberomaurusian": ["Morocco_Iberomaurusian"],
    # present-day comparison targets
    "CEU": ["CEU"], "FIN": ["FIN"], "Russian": ["Russian"],
}
RIGHT = ["Mbuti", "UstIshim", "Kostenki", "ANE", "Han", "Papuan", "Karitiana", "Iran_N", "Iberomaurusian"]
MODELS = {
    "steppe_farmer_hg": ["Yamnaya_Samara", "Anatolia_N", "WHG"],
    "steppe_farmer_hg_siberia": ["Yamnaya_Samara", "Anatolia_N", "WHG", "Baikal_EN"],
    "deep": ["EHG", "Anatolia_N", "WHG", "CHG"],
    "deep_siberia": ["EHG", "Anatolia_N", "WHG", "CHG", "Baikal_EN"],
}


# ---------------------------------------------------------------- data

def signed_url():
    """The storage URL Dataverse redirects to (valid for hours), so each range request skips the redirect."""
    import subprocess
    out = subprocess.run(["curl", "-s", "-o", "/dev/null", "-r", "0-0", "-w", "%{redirect_url}", DATAFILE],
                         capture_output=True, text=True, timeout=60).stdout.strip()
    return out or DATAFILE


def fetch_rows(rows, rlen, cache):
    cache.mkdir(parents=True, exist_ok=True)
    todo = [r for r in rows if not (cache / f"{r}.bin").exists()]
    if todo:
        url = signed_url()

        def get(r):
            start = 48 + r * rlen
            req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{start + rlen - 1}"})
            for _ in range(5):
                try:
                    data = urllib.request.urlopen(req, timeout=120).read()
                    if len(data) == rlen:
                        (cache / f"{r}.bin").write_bytes(data)
                        return
                except Exception:  # noqa: BLE001 - retry any network failure
                    pass
            raise RuntimeError(f"row {r} failed")

        print(f"downloading {len(todo)} individual records ({len(todo) * rlen / 1e6:.0f} MB)", flush=True)
        with ThreadPoolExecutor(8) as ex:
            list(ex.map(get, todo))


def decode(row, nsnp, idx):
    g = np.empty(len(row) * 4, np.int8)
    g[0::4] = (row >> 6) & 3
    g[1::4] = (row >> 4) & 3
    g[2::4] = (row >> 2) & 3
    g[3::4] = row & 3
    g = g[:nsnp][idx]
    g[g == 3] = -1
    return g


AMBIGUOUS = ({"A", "T"}, {"C", "G"})
TRANSITIONS = ({"C", "T"}, {"A", "G"})


def load_target(path, snps, transversions=False):
    """Target dosages at 1240k SNPs. Strand-ambiguous A/T and C/G SNPs are dropped: a strand
    flip in a chip file cannot be detected there, and flipped genotypes bias f-statistics."""
    rows, _ = rawfile.parse(rawfile.open_text(path))
    key = {(c, p): g for c, p, g in rows if c <= 22 and g}
    idx, dose = [], []
    for j in range(len(snps.pos)):
        c = int(snps.chrom[j])
        if c > 22:
            continue
        pair = {snps.a1[j], snps.a2[j]}
        if pair in AMBIGUOUS or (transversions and pair in TRANSITIONS):
            continue
        g = key.get((c, int(snps.pos[j])))
        if g and set(g) <= {snps.a1[j], snps.a2[j]}:
            idx.append(j)
            dose.append(sum(x == snps.a1[j] for x in g))
    return np.array(idx), np.array(dose, float)


# ---------------------------------------------------------------- statistics

def gammq(a, x):
    """Regularised upper incomplete gamma Q(a, x) (Numerical Recipes)."""
    if x <= 0:
        return 1.0
    if x < a + 1:
        s, term, n = 1 / a, 1 / a, a
        for _ in range(500):
            n += 1
            term *= x / n
            s += term
            if abs(term) < abs(s) * 1e-12:
                break
        return 1 - s * math.exp(-x + a * math.log(x) - math.lgamma(a))
    b, c, d = x + 1 - a, 1e300, 1 / (x + 1 - a)
    h = d
    for i in range(1, 500):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        d = 1e-300 if abs(d) < 1e-300 else d
        c = b + an / c
        c = 1e-300 if abs(c) < 1e-300 else c
        d = 1 / d
        h *= d * c
        if abs(d * c - 1) < 1e-12:
            break
    return math.exp(-x + a * math.log(x) - math.lgamma(a)) * h


def fit(freq, target, sources, right):
    """GLS weights, jackknife SE and chi-square p-value for target = sum w_i sources_i."""
    pops = sources + right
    ok = ~np.isnan(target)
    for p in pops:
        ok &= ~np.isnan(freq[p])
    j_snps = np.flatnonzero(ok)
    blocks = np.minimum((j_snps * N_BLOCKS) // len(target), N_BLOCKS - 1)
    t = target[ok]
    S = [freq[p][ok] for p in sources]
    R = [freq[p][ok] for p in right]
    k, m = len(sources), len(right) - 1
    # per-SNP f4 values: b_j and A_ji
    bj = np.array([(t - S[0]) * (R[0] - R[j]) for j in range(1, m + 1)])          # m x n
    Aji = np.array([[(S[i] - S[0]) * (R[0] - R[j]) for i in range(1, k)] for j in range(1, m + 1)])  # m x k-1 x n
    nb = np.bincount(blocks, minlength=N_BLOCKS).astype(float)
    def block_sums(x):
        return np.stack([np.bincount(blocks, weights=row, minlength=N_BLOCKS) for row in x.reshape(-1, x.shape[-1])]).reshape(x.shape[:-1] + (N_BLOCKS,))
    bS, AS = block_sums(bj), block_sums(Aji)
    N = nb.sum()
    b_all, A_all = bS.sum(-1) / N, AS.sum(-1) / N
    used = nb > 0
    b_loo = (bS.sum(-1, keepdims=True) - bS) / (N - nb)
    A_loo = (AS.sum(-1, keepdims=True) - AS) / (N - nb)
    h = N / nb[used]                      # weighted block jackknife (Busing et al. 1999)

    def jk_cov(vals, full):
        """vals: (..., blocks) leave-one-out values; returns covariance of the flattened statistic."""
        v = vals.reshape(-1, N_BLOCKS)[:, used]
        f = full.reshape(-1, 1)
        pseudo = h * f - (h - 1) * v
        d = pseudo - f
        return (d / np.sqrt(h - 1)) @ (d / np.sqrt(h - 1)).T / len(h)

    def solve(b, A, Qinv):
        return np.linalg.solve(A.T @ Qinv @ A, A.T @ Qinv @ b)

    w = np.linalg.lstsq(A_all, b_all, rcond=None)[0]
    for _ in range(4):
        r_loo = b_loo - np.einsum("jib,i->jb", A_loo, w)
        Q = jk_cov(r_loo, b_all - A_all @ w)
        Qinv = np.linalg.pinv(Q)
        w = solve(b_all, A_all, Qinv)
    resid = b_all - A_all @ w
    chi2 = float(resid @ Qinv @ resid)
    df = m - (k - 1)
    p = gammq(df / 2, chi2 / 2) if df > 0 else float("nan")
    w_loo = np.array([solve(b_loo[:, bk], A_loo[:, :, bk], Qinv) for bk in np.flatnonzero(used)]).T
    W_full = np.concatenate([[1 - w.sum()], w])
    W_loo = np.vstack([1 - w_loo.sum(0), w_loo])
    pseudo = h * W_full[:, None] - (h - 1) * W_loo
    se = np.sqrt(((pseudo - W_full[:, None]) ** 2 / (h - 1)).sum(1) / len(h))
    return {"weights": dict(zip(sources, W_full.round(4).tolist())), "se": dict(zip(sources, se.round(4).tolist())),
            "chi2": round(chi2, 2), "df": df, "p": p, "snps": int(ok.sum())}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--aadr", required=True)
    ap.add_argument("--target", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--transversions", action="store_true")
    args = ap.parse_args()
    prefix = args.aadr
    snps = aadr.read_snp(prefix + ".snp")
    ind = aadr.read_ind(prefix + ".ind")
    anno = aadr.read_anno(prefix.replace(".patch", "") + ".anno")
    nind, nsnp = len(ind), len(snps.pos)
    rlen = (nsnp + 3) // 4
    row_of = {gid: i for i, (gid, _s, _g) in enumerate(ind)}

    idx, dose = load_target(args.target, snps, args.transversions)
    print(f"target SNPs on 1240k: {len(idx)}", flush=True)

    rng = np.random.default_rng(3)
    members = {}
    for name, groups in POPS.items():
        seen, chosen = set(), []
        for a in anno:
            if a["group"] in groups and a["genetic_id"] in row_of and a["assessment"].startswith(("Pass", "PROVISIONAL", "MERGE")):
                if a["individual_id"] not in seen:
                    seen.add(a["individual_id"])
                    chosen.append(row_of[a["genetic_id"]])
        if len(chosen) > CAP:
            chosen = sorted(rng.choice(chosen, CAP, replace=False).tolist())
        members[name] = chosen
    all_rows = sorted({r for v in members.values() for r in v})
    cache = Path(prefix).parent / "rows1240k"
    fetch_rows(all_rows, rlen, cache)

    freq = {}
    for name, rows in members.items():
        c1 = np.zeros(len(idx))
        n = np.zeros(len(idx))
        for r in rows:
            g = decode(np.frombuffer((cache / f"{r}.bin").read_bytes(), np.uint8), nsnp, idx).astype(float)
            obs = g >= 0
            haploid = not np.any(g == 1)
            c1 += np.where(obs, g / 2 if haploid else g, 0)
            n += np.where(obs, 1 if haploid else 2, 0)
        with np.errstate(invalid="ignore", divide="ignore"):
            freq[name] = np.where(n > 0, c1 / n, np.nan)
        print(f"   {name:16} {len(rows):3} individuals, SNPs with data {int((n > 0).sum())}", flush=True)
    target = dose / 2

    right_sets = {"base": RIGHT, "no_ANE": [r for r in RIGHT if r != "ANE"],
                  "no_Iberomaurusian": [r for r in RIGHT if r != "Iberomaurusian"],
                  "plus_Natufian": RIGHT + ["Natufian"]}
    results = {}
    for rs_name, right in right_sets.items():
        print(f"\nright set {rs_name}: {', '.join(right)}")
        for tname in ["CEU", "FIN", "Russian", "you"]:
            tf = target if tname == "you" else freq[tname]
            for mname in ["steppe_farmer_hg_siberia", "deep_siberia"]:
                sources = MODELS[mname]
                r = fit(freq, tf, sources, right)
                results.setdefault(rs_name, {}).setdefault(tname, {})[mname] = r
                ws = ", ".join(f"{s} {r['weights'][s]:.0%}±{r['se'][s]:.0%}" for s in sources)
                print(f"   {tname:8} {mname:25} p={r['p']:.2g}  SNPs {r['snps']}  {ws}", flush=True)
    Path(args.out).write_text(json.dumps(results, indent=1))


if __name__ == "__main__":
    main()
