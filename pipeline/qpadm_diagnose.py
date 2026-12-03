"""Is a chip genome's qpAdm result driven by its SNPs or by its ancestry?

    python3 -I pipeline/qpadm_diagnose.py --aadr data/ref/aadr/v66.p1_1240K.aadr.patch.PUB \
        --ho data/ref/aadr/v66.p1_HO.aadr.patch.PUB --target data/raw/MyHeritage_raw_dna_data.csv

Fits the same model to (a) the chip genome, (b) single sequenced reference genomes of a
population, each restricted to the chip genome's SNPs, on two SNP subsets: SNPs that are
also on the Human Origins array and the rest. A sequenced genome is free of array
artefacts, so if the chip genome departs from them only on one subset, the departure
comes from genotyping, not from ancestry.
"""

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import aadr  # noqa: E402
import qpadm as q  # noqa: E402

MODEL = ["Yamnaya_Samara", "Anatolia_N", "WHG", "Baikal_EN"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--aadr", required=True)
    ap.add_argument("--ho", required=True)
    ap.add_argument("--target", required=True)
    args = ap.parse_args()
    snps = aadr.read_snp(args.aadr + ".snp")
    ind = aadr.read_ind(args.aadr + ".ind")
    anno = aadr.read_anno(args.aadr.replace(".patch", "") + ".anno")
    row_of = {gid: i for i, (gid, _s, _g) in enumerate(ind)}
    nsnp = len(snps.pos)
    idx, dose = q.load_target(args.target, snps)
    ho = aadr.read_snp(args.ho + ".snp")
    ho_key = set(zip(ho.chrom.tolist(), ho.pos.tolist()))
    on_ho = np.array([(int(snps.chrom[j]), int(snps.pos[j])) in ho_key for j in idx])
    print(f"target SNPs: {len(idx)}, of them on Human Origins: {int(on_ho.sum())}")

    cache = Path(args.aadr).parent / "rows1240k"
    rng = np.random.default_rng(3)
    freq = {}
    for name in MODEL + q.RIGHT:
        rows = []
        seen = set()
        for a in anno:
            if a["group"] in q.POPS[name] and a["genetic_id"] in row_of and a["assessment"].startswith(("Pass", "PROVISIONAL", "MERGE")) and a["individual_id"] not in seen:
                seen.add(a["individual_id"])
                rows.append(row_of[a["genetic_id"]])
        if len(rows) > q.CAP:
            rows = sorted(rng.choice(rows, q.CAP, replace=False).tolist())
        q.fetch_rows(rows, (nsnp + 3) // 4, cache)
        c1, n = np.zeros(len(idx)), np.zeros(len(idx))
        for r in rows:
            g = q.decode(np.frombuffer((cache / f"{r}.bin").read_bytes(), np.uint8), nsnp, idx).astype(float)
            obs, hap = g >= 0, not np.any(g == 1)
            c1 += np.where(obs, g / 2 if hap else g, 0)
            n += np.where(obs, 1 if hap else 2, 0)
        with np.errstate(invalid="ignore", divide="ignore"):
            freq[name] = np.where(n > 0, c1 / n, np.nan)

    singles = []
    for a in anno:
        if a["group"] == "Russian" and a["genetic_id"] in row_of:
            r = row_of[a["genetic_id"]]
            if (cache / f"{r}.bin").exists():
                g = q.decode(np.frombuffer((cache / f"{r}.bin").read_bytes(), np.uint8), nsnp, idx).astype(float)
                singles.append(np.where(g >= 0, g / 2, np.nan))
    print(f"single sequenced Russian genomes: {len(singles)}")

    for label, mask in (("all SNPs", np.ones(len(idx), bool)), ("on Human Origins", on_ho), ("not on Human Origins", ~on_ho)):
        fr = {k: np.where(mask, v, np.nan) for k, v in freq.items()}
        you = q.fit(fr, np.where(mask, dose / 2, np.nan), MODEL, q.RIGHT)
        ws = [q.fit(fr, np.where(mask, s, np.nan), MODEL, q.RIGHT)["weights"] for s in singles]
        print(f"\n{label}: SNPs used {you['snps']}")
        for src in MODEL:
            vals = np.array([w[src] for w in ws])
            print(f"   {src:15} you {you['weights'][src]:6.1%} ± {you['se'][src]:4.1%}   "
                  f"single Russians median {np.median(vals):6.1%}, range {vals.min():6.1%} … {vals.max():6.1%}")
        print(f"   p-value you {you['p']:.2g}")


if __name__ == "__main__":
    main()
