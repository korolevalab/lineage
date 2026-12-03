"""Neanderthal alleles in one genome, compared with sequenced Europeans (AADR 1240k).

    python3 -I pipeline/neanderthal.py --aadr data/ref/aadr/v66.p1_1240K.aadr.patch.PUB \
        --target data/raw/MyHeritage_raw_dna_data.csv --out data/derived/neanderthal.json

A "Neanderthal allele" is a derived allele (not the chimpanzee one) that all three
high-coverage Neanderthals (Altai, Vindija, Chagyrskaya) carry in both copies and that
is absent from sub-Saharan Africans (1000 Genomes YRI, ESN, LWK, GWD, MSL, plus Mbuti).
Outside Africa such alleles come almost only from Neanderthal admixture. The count in
a genome is compared with the same count in single sequenced Europeans.

A chip can add false copies: a homozygous site miscalled as heterozygous creates an
allele that is not there. Sites where the allele is common enough in Europeans
(>= MIN_EUR) are used, so a handful of errors moves the count little, and the chip's
excess heterozygosity is reported next to the result.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import aadr  # noqa: E402
import qpadm as q  # noqa: E402

ARCHAIC = {"Altai": "AltaiNeanderthal.DG", "Vindija": "Vindija.DG", "Chagyrskaya": "Chagyrskaya8.DG", "Chimp": "Chimp.REF"}
AFRICA = ["YRI", "ESN", "LWK", "GWD", "MSL", "Mbuti", "Yoruba"]
EUROPE = {"CEU": 40, "FIN": 30, "Russian": 27, "GBR": 30, "TSI": 30}
MIN_EUR = 0.02

# Known Neanderthal haplotypes, read through chip SNPs in strong LD with the lead variant in
# 1000 Genomes CEU (Ensembl): the tag allele that travels with the Neanderthal haplotype.
KNOWN = [
    {"id": "covid_chr3", "rsid": "rs17078348", "chrom": 3, "pos": 45847241, "allele": "G", "lead": "rs73064425", "r2": 0.83,
     "ru": {"title": "Неандертальский участок на 3-й хромосоме",
            "has": "Есть, копий: {n} из 2. Этот участок связан с тяжёлым течением COVID-19, примерно в 1,6–2 раза выше шанс тяжёлой формы на копию.",
            "no": "Нет: неандертальского варианта, связанного с тяжёлым COVID-19, в ваших копиях нет.",
            "note": "Участок длиной около 50 тысяч позиций унаследован от неандертальцев (Zeberg, Pääbo 2020). Он есть примерно у 8% европейцев и у половины жителей Южной Азии."},
     "en": {"title": "The Neanderthal stretch on chromosome 3",
            "has": "Present, {n} of 2 copies. The stretch is linked to severe COVID-19, roughly 1.6–2 times higher odds of severe illness per copy.",
            "no": "Absent: you do not carry the Neanderthal variant linked to severe COVID-19.",
            "note": "A stretch of about 50 thousand bases inherited from Neanderthals (Zeberg & Pääbo 2020). About 8% of Europeans and half of South Asians carry it."}},
    {"id": "oas1", "rsid": "rs2660", "chrom": 12, "pos": 113357442, "allele": "G", "lead": "rs10774671", "r2": 0.96,
     "ru": {"title": "Неандертальская версия гена OAS1",
            "has": "Есть, копий: {n} из 2. Эта версия OAS1 немного защищает от тяжёлого COVID-19, примерно на 10% меньше шанс на копию.",
            "no": "Нет: у вас обычная версия OAS1, как примерно у 40% европейцев.",
            "note": "У европейцев защитная версия OAS1 пришла с неандертальским участком (Zeberg, Pääbo 2021). Ген помогает клетке разрушать РНК вирусов."},
     "en": {"title": "The Neanderthal version of OAS1",
            "has": "Present, {n} of 2 copies. This OAS1 version gives mild protection against severe COVID-19, about 10% lower odds per copy.",
            "no": "Absent: you have the common OAS1 version, like about 40% of Europeans.",
            "note": "In Europeans the protective OAS1 version came with a Neanderthal stretch (Zeberg & Pääbo 2021). The gene helps cells destroy viral RNA."}},
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--aadr", required=True)
    ap.add_argument("--target", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--export", help="write site definitions and the European reference for the app")
    args = ap.parse_args()
    snps = aadr.read_snp(args.aadr + ".snp")
    ind = aadr.read_ind(args.aadr + ".ind")
    anno = aadr.read_anno(args.aadr.replace(".patch", "") + ".anno")
    row_of = {gid: i for i, (gid, _s, _g) in enumerate(ind)}
    nsnp = len(snps.pos)
    rlen = (nsnp + 3) // 4
    cache = Path(args.aadr).parent / "rows1240k"
    idx, dose = q.load_target(args.target, snps)

    groups = {}
    for name in AFRICA + list(EUROPE):
        rows, seen = [], set()
        for a in anno:
            if a["group"] == name and a["genetic_id"] in row_of and a["assessment"].startswith(("Pass", "PROVISIONAL", "MERGE")) and a["individual_id"] not in seen:
                seen.add(a["individual_id"])
                rows.append(row_of[a["genetic_id"]])
        groups[name] = rows[: EUROPE.get(name, 200)]
    arch_rows = {k: row_of[v] for k, v in ARCHAIC.items()}
    q.fetch_rows(sorted({r for v in groups.values() for r in v} | set(arch_rows.values())), rlen, cache)

    def geno(r):
        g = q.decode(np.frombuffer((cache / f"{r}.bin").read_bytes(), np.uint8), nsnp, idx).astype(float)
        g[g < 0] = np.nan
        return g

    arch = {k: geno(r) for k, r in arch_rows.items()}
    afr = np.array([geno(r) for name in AFRICA for r in groups[name]])
    eur_ind = {name: np.array([geno(r) for r in groups[name]]) for name in EUROPE}
    eur_all = np.vstack(list(eur_ind.values()))
    nea = np.array([arch[k] for k in ("Altai", "Vindija", "Chagyrskaya")])
    chimp = arch["Chimp"]
    n_hom1 = np.sum(nea == 2, 0)
    n_hom2 = np.sum(nea == 0, 0)
    # Neanderthal allele: homozygous in at least two of three Neanderthals, none homozygous for the other,
    # and different from the chimpanzee allele (derived)
    nea1 = (n_hom1 >= 2) & (n_hom2 == 0) & (chimp == 0)
    nea2 = (n_hom2 >= 2) & (n_hom1 == 0) & (chimp == 2)
    with np.errstate(invalid="ignore"):
        afr_f1 = np.nanmean(afr, 0) / 2
        eur_f1 = np.nanmean(eur_all, 0) / 2
    afr_n = np.sum(~np.isnan(afr), 0)
    eur_n = np.sum(~np.isnan(eur_all), 0)
    covered = (afr_n >= 400) & (eur_n >= 140)
    f_afr = np.where(nea1, afr_f1, 1 - afr_f1)       # frequency of the Neanderthal allele
    f_eur = np.where(nea1, eur_f1, 1 - eur_f1)
    is_nea = (nea1 | nea2) & covered
    sites = is_nea & (f_afr <= 0.01) & (f_eur >= 0.01)
    null = is_nea & (f_afr == 0) & (f_eur == 0)      # no carrier among sequenced Africans and Europeans
    print(f"Neanderthal-allele sites: {int(sites.sum())}; control sites with no carrier: {int(null.sum())}")

    def copies(g, mask):
        c = np.where(nea1, g, 2 - g)
        ok = mask & ~np.isnan(g)
        return c[ok], int(ok.sum())

    cu, nu = copies(dose, sites)
    cn, nn = copies(dose, null)
    err = float(cn.sum() / nn) if nn else 0.0          # false copies per site, from control sites
    raw_rate = float(cu.sum() / (2 * nu))
    corr_rate = float((cu.sum() - err * nu) / (2 * nu))
    boot = []
    rng = np.random.default_rng(5)
    for _ in range(1000):
        i = rng.integers(0, len(cu), len(cu))
        j = rng.integers(0, len(cn), len(cn))
        e = cn[j].sum() / len(cn)
        boot.append((cu[i].sum() - e * len(cu)) / (2 * len(cu)))
    lo, hi = np.quantile(boot, [0.025, 0.975])
    rates = {}
    for name, M in eur_ind.items():
        rr = []
        for g in M:
            c, n = copies(g, sites)
            rr.append(float(c.sum() / (2 * n)))
        rates[name] = rr
    all_rates = np.concatenate(list(rates.values()))
    med = float(np.median(all_rates))
    print(f"you: {cu.sum():.0f} copies at {nu} sites; raw rate {raw_rate:.4f}; chip false copies per site {err:.4f} "
          f"({cn.sum():.0f} copies at {nn} control sites); corrected rate {corr_rate:.4f} (95% {lo:.4f}–{hi:.4f})")
    for name, r in rates.items():
        print(f"   {name:8} n={len(r):2}  median {np.median(r):.4f}  range {min(r):.4f}–{max(r):.4f}")
    # mid-rank percentile on the same 5-decimal values the app uses; ties count half
    rr, x = np.round(all_rates, 5), round(corr_rate, 5)
    pct = float((np.sum(rr < x) + 0.5 * np.sum(rr == x)) / len(rr))
    print(f"corrected: {corr_rate / med:.2f} of the median European, percentile {pct:.0%}; "
          f"if the median European carries 2.0 % Neanderthal DNA: {2.0 * corr_rate / med:.2f} % ({2.0 * lo / med:.2f}–{2.0 * hi / med:.2f})")
    if args.export:
        def site_rows(mask):
            j = np.flatnonzero(mask)
            return [[int(snps.chrom[idx[k]]), int(snps.pos[idx[k]]), str(snps.a1[idx[k]] if nea1[k] else snps.a2[idx[k]]),
                     str(snps.a2[idx[k]] if nea1[k] else snps.a1[idx[k]])] for k in j]
        Path(args.export).write_text(json.dumps({
            "sites": site_rows(sites), "control": site_rows(null), "median_percent": 2.0,
            "europeans": {k: [round(x, 5) for x in v] for k, v in rates.items()},
            "known": KNOWN,
        }, ensure_ascii=False, separators=(",", ":")))
        print("exported", args.export)
    Path(args.out).write_text(json.dumps({
        "sites": int(sites.sum()), "control_sites": int(null.sum()), "you": {"raw": raw_rate, "corrected": corr_rate, "lo": float(lo), "hi": float(hi), "chip_error_per_site": err},
        "europeans": {k: {"median": float(np.median(v)), "min": float(min(v)), "max": float(max(v))} for k, v in rates.items()},
        "median_european": med, "percentile": pct, "relative": corr_rate / med,
    }))


if __name__ == "__main__":
    main()
