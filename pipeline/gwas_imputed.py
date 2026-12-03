"""Re-score the GWAS Catalog traits with imputed dosages (all hits of each study).

    python3 -I pipeline/gwas_imputed.py --catalog data/ref/gwas/unz/gwas-catalog-download-associations-alt-full.tsv \
        --chip data/raw/MyHeritage_raw_dna_data.csv --imputed data/derived/imputed --out data/derived/gwas_scores_imputed.json

Same studies and rules as pipeline/gwas_scores.py, but a hit counts if it is in the
imputed genome, not only on the chip. Imputed SNPs count only when Beagle is confident
(genotype probability >= 0.95), as hard calls; uncertain dosages are biased toward the
global panel frequency. Hits are clumped at 500 kb by GRCh37 position, strongest first.
"""

import argparse
import gzip
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import gwas_scores as gs  # noqa: E402

# An imputed dosage the model is unsure of is drawn toward the frequency in the whole
# 1000 Genomes panel, not in Europeans, which shifts a score toward the world average.
# Only confident imputed genotypes are used, as hard calls.
GP_MIN = 0.95


def read_imputed(folder, wanted):
    out = {}
    for c in range(1, 23):
        path = Path(folder) / f"chr{c}.vcf.gz"
        if not path.exists():
            continue
        with gzip.open(path, "rt") as f:
            for line in f:
                if line[0] == "#":
                    continue
                p = line.split("\t", 10)
                ids = p[2].split(";")
                hit = next((i for i in ids if i in wanted), None)
                if not hit or "," in p[4]:
                    continue  # multi-allelic sites are skipped
                fmt = dict(zip(p[8].split(":"), p[9].rstrip("\n").split(":")))
                imputed = "IMP" in p[7]
                gp = [float(x) for x in fmt.get("GP", "1,0,0").split(",")]
                if imputed and max(gp) < GP_MIN:
                    continue  # uncertain dosages are pulled toward the global panel frequency: leave them out
                ds = float(gp.index(max(gp))) if imputed else float(fmt.get("DS", 0))
                out[hit] = (c, int(p[1]), p[3], p[4], ds, imputed)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalog", required=True)
    ap.add_argument("--chip", required=True)
    ap.add_argument("--imputed", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    by_study, meta_study = gs.read_catalog(args.catalog)
    chip = gs.read_genotypes(args.chip)
    choice = {}
    for tid, studies in by_study.items():
        ok = {a: v for a, v in studies.items() if len({h["rs"] for h in v}) >= gs.MIN_HITS}
        if ok:
            choice[tid] = max(ok, key=lambda a: (len({h["rs"] for h in ok[a] if h["rs"] in chip}), meta_study[a]["n"]))
    wanted = {h["rs"] for tid, acc in choice.items() for h in by_study[tid][acc]}
    imp = read_imputed(args.imputed, wanted)
    print(f"hits in the chosen studies: {len(wanted)}; found in the imputed genome: {len(imp)}", flush=True)
    ens = gs.ensembl(sorted(imp), Path(args.catalog).parent / "ensembl_cache.json")
    results = {}
    for tid in gs.TRAITS:
        if tid not in choice:
            continue
        acc = choice[tid]
        hits = sorted(by_study[tid][acc], key=lambda h: h["p"])
        kept, used = [], []
        for h in hits:
            v, e = imp.get(h["rs"]), ens.get(h["rs"])
            if not v or not e:
                continue
            c, pos, ref, alt, ds, imputed = v
            alleles = {ref, alt}
            if alleles in ({"A", "T"}, {"C", "G"}):
                continue
            a = h["allele"] if h["allele"] in alleles else gs.COMPLEMENT[h["allele"]]
            if a not in alleles:
                continue
            if any(k[0] == c and abs(k[1] - pos) < 500_000 for k in kept):
                continue
            fe = e["freq"].get("EUR", {}).get(a)
            ff = e["freq"].get("FIN", {}).get(a, fe)
            if fe is None:
                continue
            kept.append((c, pos))
            dose = ds if a == alt else 2 - ds
            used.append((h["w"], dose, fe, ff if ff is not None else fe, imputed))
        if len(used) < 5:
            continue
        S = sum(w * d for w, d, *_ in used)
        out = {}
        # bootstrap over SNPs: where the percentile lands with another draw of variants
        import random
        rnd = random.Random(7)
        boot = []
        for _ in range(500):
            sample = [used[rnd.randrange(len(used))] for _ in used]
            Sb = sum(w * d for w, d, *_ in sample)
            mb = sum(2 * u[2] * u[0] for u in sample)
            vb = sum(2 * u[2] * (1 - u[2]) * u[0] ** 2 for u in sample)
            boot.append(0.5 * (1 + math.erf((Sb - mb) / math.sqrt(vb) / math.sqrt(2))) if vb > 0 else 0.5)
        boot.sort()
        out["boot"] = {"lo": boot[25], "hi": boot[474]}
        for ref_name, col in (("eur", 2), ("fin", 3)):
            mu = sum(2 * u[col] * u[0] for u in used)
            var = sum(2 * u[col] * (1 - u[col]) * u[0] ** 2 for u in used)
            z = (S - mu) / math.sqrt(var) if var > 0 else 0.0
            out[ref_name] = {"z": z, "pct": 0.5 * (1 + math.erf(z / math.sqrt(2)))}
        cat, ru, en, _n = gs.TRAITS[tid]
        results[tid] = {"category": cat, "ru": ru, "en": en, "study": {**meta_study[acc], "accession": acc},
                        "hits_in_study": len({h["rs"] for h in hits}), "used": len(used),
                        "used_imputed": sum(1 for u in used if u[4]), **out}
        print(f"{ru:40} {len(used):5}/{results[tid]['hits_in_study']:5} SNPs ({results[tid]['used_imputed']} imputed)  "
              f"EUR {out['eur']['pct']:5.0%} (90% {out['boot']['lo']:.0%}–{out['boot']['hi']:.0%})  FIN {out['fin']['pct']:5.0%}", flush=True)
    Path(args.out).write_text(json.dumps(results, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
