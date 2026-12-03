"""Project ancient individuals onto the map views and add them to the app model.

    python3 -I pipeline/ancient.py --aadr data/ref/aadr/v66.p1_HO.aadr.patch.PUB --model app/model

Ancient genomes in AADR are mostly pseudo-haploid (one read drawn per SNP, so 0 or 2)
and incomplete. They are projected by the same least-squares projection as a user's
file, over the SNPs they have. People with fewer than MIN_SNPS of the model's SNPs, and
groups flagged as outliers or relatives in their label, are left out.
"""

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import aadr  # noqa: E402
from analyze import load  # noqa: E402
from build_model import pack  # noqa: E402

MIN_SNPS = 8000

# label id: (AADR group ids, ru, en, period id)
GROUPS = {
    "karelia_hg": (["Russia_Karelia_Mesolithic", "Russia_Karelia_Mesolithic_HG"], "Охотники-собиратели Карелии", "Karelian hunter-gatherers", "meso"),
    "vologda_hg": (["Russia_Vologda_Mesolithic"], "Охотники-собиратели Вологодчины", "Vologda hunter-gatherers", "meso"),
    "samara_hg": (["Russia_Samara_EN_Mesolithic"], "Охотники-собиратели Самары", "Samara hunter-gatherers", "meso"),
    "whg": (["Serbia_IronGates_Mesolithic", "Luxembourg_Loschbour_Mesolithic"], "Западные охотники-собиратели", "Western hunter-gatherers", "meso"),
    "chg": (["Georgia_KotiasKlde_Mesolithic"], "Охотники-собиратели Кавказа", "Caucasus hunter-gatherers", "meso"),
    "anatolia_n": (["Turkey_N"], "Земледельцы неолитической Анатолии", "Neolithic Anatolian farmers", "neo"),
    "ekaterinovka": (["Russia_Samara_Eneolithic_Ekaterinovka"], "Энеолит Самары (Екатериновка)", "Samara Eneolithic (Ekaterinovka)", "eneo"),
    "khvalynsk": (["Russia_Saratov_Eneolithic_Khvalynsk"], "Хвалынская культура", "Khvalynsk culture", "eneo"),
    "tatarstan_eneo": (["Russia_Tatarstan_Eneolithic"], "Энеолит Татарстана", "Tatarstan Eneolithic", "eneo"),
    "yamnaya_samara": (["Russia_Samara_EBA_Yamnaya"], "Ямная культура, Самара", "Yamnaya, Samara", "bronze"),
    "yamnaya_orenburg": (["Russia_Orenburg_EBA_Yamnaya"], "Ямная культура, Оренбуржье", "Yamnaya, Orenburg", "bronze"),
    "poltavka": (["Russia_Samara_MBA_Poltavka"], "Полтавкинская культура", "Poltavka culture", "bronze"),
    "corded_ware": (["Czechia_EBA_CordedWare"], "Шнуровая керамика (Чехия)", "Corded Ware (Czechia)", "bronze"),
    "fatyanovo": (["Russia_Yaroslavl_EMBA"], "Фатьяновская культура", "Fatyanovo culture", "bronze"),
    "sintashta": (["Russia_Chelyabinsk_MLBA_Sintashta"], "Синташтинская культура", "Sintashta culture", "bronze"),
    "srubnaya": (["Russia_Samara_LBA_Srubnaya"], "Срубная культура, Самара", "Srubnaya, Samara", "bronze"),
    "bashkortostan_lba": (["Russia_Bashkortostan_LBA"], "Поздняя бронза Башкортостана", "Late Bronze Age Bashkortostan", "bronze"),
    "oleni": (["Russia_BolshoyOleniyOstrov_MBA"], "Большой Олений остров", "Bolshoy Oleniy Ostrov", "bronze"),
    "scythian": (["Ukraine_LIA_Scythian"], "Скифы", "Scythians", "iron"),
    "sarmatian": (["Russia_EarlySarmatian", "Russia_Orenburg_EarlySarmatian", "Russia_Sarmatian"], "Сарматы", "Sarmatians", "iron"),
    "pyany_bor": (["Russia_Bashkortostan_EIA2_PyanyBor"], "Пьяноборская культура", "Pyany Bor culture", "iron"),
    "ryazan_oka": (["Russia_Roman_RyazanOka"], "Рязано-окские могильники", "Ryazan-Oka burials", "iron"),
    "levanluhta": (["Finland_Levanluhta", "Finland_Levanluhta-2", "Finland_Levanluhta_IA"], "Левянлухта (Финляндия)", "Levänluhta (Finland)", "iron"),
    "early_bulgar": (["Russia_Tatarstan_EarlyMedieval_EarlyBulgar"], "Ранние волжские булгары", "Early Volga Bulgars", "medieval"),
    "chiyalik": (["Russia_Tatarstan_Medieval_EarlyChiyalik", "Russia_Bashkortostan_Medieval_LateChiyalik"], "Чияликская культура", "Chiyalik culture", "medieval"),
    "khazar_samara": (["Russia_Samara_Khazar"], "Хазарский период, Самара", "Khazar period, Samara", "medieval"),
    "golden_horde": (["Ukraine_GoldenHorde_LateMedieval"], "Золотая Орда", "Golden Horde", "medieval"),
    "early_slavs": (["Poland_EarlyMedieval_Slav", "Poland_EarlySlav"], "Ранние славяне (Польша)", "Early Slavs (Poland)", "medieval"),
    "old_rus": (["Russia_Medieval_OldRus", "Ukraine_Medieval_OldRus", "Russia_Viking", "Ukraine_EarlyMedieval_Viking_OldRus"], "Древняя Русь", "Kievan Rus' era", "medieval"),
}
PERIODS = {
    "meso": ("Мезолит", "Mesolithic"), "neo": ("Неолит", "Neolithic"), "eneo": ("Энеолит", "Eneolithic"),
    "bronze": ("Бронзовый век", "Bronze Age"), "iron": ("Железный век и античность", "Iron Age & antiquity"),
    "medieval": ("Средневековье", "Middle Ages"),
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--aadr", required=True)
    ap.add_argument("--model", required=True)
    args = ap.parse_args()
    meta, arrays = load(args.model)
    snps = aadr.read_snp(args.aadr + ".snp")
    tg = aadr.TGeno(args.aadr + ".geno")
    ind = aadr.read_ind(args.aadr + ".ind")
    anno = aadr.read_anno(args.aadr.replace(".patch", "") + ".anno")
    row_of = {gid: i for i, (gid, _s, _g) in enumerate(ind)}
    key = {(int(c), int(p)): j for j, (c, p) in enumerate(zip(snps.chrom, snps.pos))}
    snp_idx = np.array([key[(int(c), int(p))] for c, p in zip(arrays["snp_chrom"], arrays["snp_pos"])])
    group_of = {g: k for k, (ids, *_r) in GROUPS.items() for g in ids}

    chosen = {}
    for a in anno:
        k = group_of.get(a["group"])
        if not k or a["genetic_id"] not in row_of or "QUESTIONABLE" in a["assessment"].upper():
            continue
        prev = chosen.get(a["individual_id"])
        if prev is None:
            chosen[a["individual_id"]] = (k, a)
    people, G = [], []
    for k, a in chosen.values():
        g = tg.individual(row_of[a["genetic_id"]], snp_idx)
        if (g >= 0).sum() < MIN_SNPS:
            continue
        people.append((k, a))
        G.append(g)
    G = np.array(G)
    print(f"ancient individuals with >= {MIN_SNPS} model SNPs: {len(people)}")

    K = meta["n_pcs"]
    names = list(GROUPS)
    out_arrays = {n: arrays[n] for n in meta["arrays"]}
    out_arrays["anc_group"] = np.array([names.index(k) for k, _a in people], np.uint16)
    out_arrays["anc_snps"] = (G >= 0).sum(1).astype(np.uint32)
    groups_meta = []
    for name in meta["views"]:
        v = meta["views"][name]
        W = arrays[f"{name}_W"].astype(np.float64) * np.array(v["W_scale"])
        p = arrays[f"{name}_p"].astype(np.float64)
        usable = p >= 0
        coords = np.zeros((len(people), K))
        for i, g in enumerate(G):
            ok = (g >= 0) & usable
            x = (g[ok] - 2 * p[ok]) / np.sqrt(2 * p[ok] * (1 - p[ok]))
            Wo = W[ok]
            coords[i] = np.linalg.solve(Wo.T @ Wo, Wo.T @ x)
        out_arrays[f"{name}_anc_coords"] = coords.astype(np.float32)
        cent = defaultdict(list)
        for (k, _a), c in zip(people, coords):
            cent[k].append(c)
        v["anc_centroids"] = {k: np.median(cs, 0).round(5).tolist() for k, cs in cent.items()}
    for k in names:
        members = [a for kk, a in people if kk == k]
        if not members:
            continue
        dates = [float(a["date_bp"]) for a in members if a["date_bp"].strip().replace(".", "").isdigit()]
        ids, ru, en, period = GROUPS[k]
        groups_meta.append({"id": k, "ru": ru, "en": en, "period": period, "n": len(members),
                            "date_bp": round(float(np.median(dates))) if dates else None, "aadr": ids})
        print(f"   {ru:36} n={len(members):3}  ~{groups_meta[-1]['date_bp']} BP")
    meta["ancient"] = {"groups": groups_meta, "periods": PERIODS, "order": names, "min_snps": MIN_SNPS}
    index = pack(out_arrays, Path(args.model))
    meta["arrays"] = index
    (Path(args.model) / "model.json").write_text(json.dumps(meta, ensure_ascii=False, separators=(",", ":")))
    print("model updated:", (Path(args.model) / "model.bin").stat().st_size / 1e6, "MB")


if __name__ == "__main__":
    main()
