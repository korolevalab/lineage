"""Ancestry from ancient sources on the model's SNPs, calibrated on reference people.

    python3 -I pipeline/ancient_components.py --aadr data/ref/aadr/v66.p1_HO.aadr.patch.PUB \
        --chip data/raw/MyHeritage_raw_dna_data.csv --model app/model \
        --target data/raw/MyHeritage_raw_dna_data.csv --out data/derived/ancient_components.json [--add-to-model]

The same mixture model as the ancestry components (EM + SQUAREM, block jackknife), with
five distal sources pooled from ancient individuals: western and eastern hunter-gatherers,
Neolithic Anatolian farmers, early Caucasus and Iranian people, Neolithic Baikal. The
estimate is computed the same way for present-day reference people, so a chip genome is
always compared with people whose numbers were obtained by the same procedure.
"""

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import aadr  # noqa: E402
import rawfile  # noqa: E402
from analyze import load, match  # noqa: E402
from build_model import pack  # noqa: E402
from mixture import em_batch, source_freqs  # noqa: E402
from pairs import reference  # noqa: E402

SOURCES = {
    "whg": (["Luxembourg_Loschbour_Mesolithic", "France_Mesolithic", "England_Mesolithic", "Serbia_IronGates_Mesolithic"],
            "Западные охотники-собиратели", "Western hunter-gatherers"),
    "ehg": (["Russia_Karelia_Mesolithic", "Russia_Karelia_Mesolithic_HG", "Russia_Samara_EN_Mesolithic", "Russia_Vologda_Mesolithic"],
            "Восточные охотники-собиратели", "Eastern hunter-gatherers"),
    "anatolia_n": (["Turkey_N"], "Земледельцы неолитической Анатолии", "Neolithic Anatolian farmers"),
    "iran_chg": (["Georgia_KotiasKlde_Mesolithic", "Georgia_Satsurblia_LateUP", "Iran_GanjDareh_N"],
                 "Ранние жители Кавказа и Ирана", "Early Caucasus and Iran"),
    "baikal": (["Russia_Irkutsk_EN"], "Неолит Прибайкалья", "Neolithic Baikal"),
}
COMPARE = ["Russian", "Belarusian", "Ukrainian", "Lithuanian", "Estonian", "FIN", "Karelian", "Mordovian", "Tatar_Mishar",
           "Tatar_Kazan", "Chuvash", "Udmurt", "Bashkir", "CEU", "GBR", "French", "TSI", "Sardinian", "Greek", "Georgian",
           "Armenian", "Adygei", "Kazakh"]
B = 50


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--aadr", required=True)
    ap.add_argument("--chip", required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--target", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--add-to-model", action="store_true")
    args = ap.parse_args()
    meta, arrays, G, people = reference(args.aadr, args.chip, args.model)
    snps = aadr.read_snp(args.aadr + ".snp")
    tg = aadr.TGeno(args.aadr + ".geno")
    ind = aadr.read_ind(args.aadr + ".ind")
    anno = aadr.read_anno(args.aadr.replace(".patch", "") + ".anno")
    row_of = {gid: i for i, (gid, _s, _g) in enumerate(ind)}
    key = {(int(c), int(p)): j for j, (c, p) in enumerate(zip(snps.chrom, snps.pos))}
    snp_idx = np.array([key[(int(c), int(p))] for c, p in zip(arrays["snp_chrom"], arrays["snp_pos"])])

    c1s, ns = [], []
    for sid, (groups, ru, _en) in SOURCES.items():
        seen, c1, n = set(), np.zeros(len(snp_idx)), np.zeros(len(snp_idx))
        for a in anno:
            if a["group"] in groups and a["genetic_id"] in row_of and a["assessment"].startswith(("Pass", "PROVISIONAL", "MERGE")) and a["individual_id"] not in seen:
                seen.add(a["individual_id"])
                g = tg.individual(row_of[a["genetic_id"]], snp_idx).astype(float)
                obs = g >= 0
                hap = not np.any(g == 1)
                c1 += np.where(obs, g / 2 if hap else g, 0)
                n += np.where(obs, 1 if hap else 2, 0)
        print(f"   {ru:36} {len(seen):3} individuals, median alleles per SNP {np.median(n):.0f}")
        c1s.append(c1)
        ns.append(n)
    F = source_freqs(np.array(c1s).T, np.array(ns).T)
    Fq = np.round(F * 65535).clip(0, 65535).astype(np.uint16)
    Fd = (Fq.astype(np.float64) + 0.5) / 65536

    rows, _info = rawfile.parse(rawfile.open_text(args.target))
    g, stats = match(meta, arrays, rows)
    obs = np.flatnonzero(g >= 0)
    q = em_batch(g[obs][None, :], Fd[obs])[0]
    blocks = (obs * B) // meta["n_snps"]
    reps = np.array([em_batch(g[obs[blocks != b]][None, :], Fd[obs[blocks != b]], q[None, :], 60, 1e-6)[0] for b in range(B)])
    se = np.sqrt((B - 1) / B * ((reps - reps.mean(0)) ** 2).sum(0))
    names = list(SOURCES)
    print("\nyou: " + ", ".join(f"{SOURCES[s][1]} {a:.1%} ± {1.96 * e:.1%}" for s, a, e in zip(names, q, se)))

    pop_of = np.array([p["pop"] for p in people])
    sel = np.flatnonzero(np.isin(pop_of, COMPARE))
    Q = np.zeros((len(people), len(names)))
    for start in range(0, len(sel), 300):
        b = sel[start:start + 300]
        Q[b] = em_batch(G[b], Fd)
    summary = {}
    print(f"\n{'population':16} n   " + "  ".join(f"{s:>12}" for s in names))
    for p in COMPARE:
        m = Q[pop_of == p]
        summary[p] = {"median": np.median(m, 0).round(4).tolist(), "q10": np.quantile(m, .1, 0).round(4).tolist(),
                      "q90": np.quantile(m, .9, 0).round(4).tolist(), "n": int(len(m))}
        print(f"{p:16} {len(m):3} " + "  ".join(f"{x:12.1%}" for x in np.median(m, 0)))
    ru = Q[pop_of == "Russian"]
    print("\nyour percentile among reference Russians: " + ", ".join(f"{SOURCES[s][1]} {(ru[:, k] < q[k]).mean():.0%}" for k, s in enumerate(names)))
    Path(args.out).write_text(json.dumps({"q": q.tolist(), "se": se.tolist(), "sources": names, "populations": summary}, ensure_ascii=False))

    if args.add_to_model:
        out_arrays = {n: arrays[n] for n in meta["arrays"]}
        out_arrays["anc_source_F"] = Fq
        out_arrays["ref_Qanc"] = np.round(Q * 10000).astype(np.uint16)
        meta["ancient_sources"] = {"order": names, "sources": {s: {"ru": v[1], "en": v[2], "groups": v[0]} for s, v in SOURCES.items()},
                                   "computed_for": COMPARE}
        meta["arrays"] = pack(out_arrays, Path(args.model))
        (Path(args.model) / "model.json").write_text(json.dumps(meta, ensure_ascii=False, separators=(",", ":")))
        print("added to the model")


if __name__ == "__main__":
    main()
