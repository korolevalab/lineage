"""Trait scores for one genome from the GWAS Catalog, compared with Europeans.

    python3 -I pipeline/gwas_scores.py --catalog data/ref/gwas/unz/<associations>.tsv \
        --target data/raw/MyHeritage_raw_dna_data.csv --out data/derived/gwas_scores.json

For each configured trait the script takes one large study (consistent effect units),
its genome-wide significant hits (p <= 5e-8) that are genotyped in the file, harmonises
the reported risk allele to the forward strand with Ensembl (strand-ambiguous A/T and
C/G SNPs are dropped), keeps the strongest hit per 500 kb, and sums the effect sizes
(log odds ratio or signed beta) over the person's risk-allele counts. The score is set
against the distribution expected in Europeans from 1000 Genomes allele frequencies,
assuming Hardy-Weinberg and independent SNPs: mean sum(2 f w), variance sum(2 f (1 - f) w^2).

Only rsIDs of catalogue hits are sent to Ensembl; genotypes stay on this machine.
"""

import argparse
import csv
import json
import math
import re
import sys
import time
import urllib.request
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

csv.field_size_limit(10 ** 9)
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}

# id: (category, ru, en, EFO mapped trait names). Cancers, dementia, psychiatric and
# cognitive traits are left out on purpose; so are hair, eye and skin colour, whose
# catalogue effects have no consistent direction (categorical colour scales).
TRAITS = {
    "height": ("body", "Рост", "Height", ["body height"]),
    "bmi": ("body", "Индекс массы тела", "Body mass index", ["body mass index"]),
    "whr": ("body", "Отношение талии к бёдрам", "Waist-to-hip ratio", ["waist-hip ratio"]),
    "menarche": ("body", "Возраст первой менструации", "Age at menarche", ["age at menarche"]),
    "menopause": ("body", "Возраст менопаузы", "Age at menopause", ["age at menopause"]),
    "freckles": ("looks", "Веснушки", "Freckles", ["freckles"]),
    "tanning": ("looks", "Склонность к загару", "Tanning ability", ["suntan"]),
    "sunburn": ("looks", "Склонность к солнечным ожогам", "Sunburn", ["sunburn"]),
    "chronotype": ("life", "Жаворонок или сова", "Lark or owl", ["chronotype measurement"]),
    "sleep": ("life", "Длительность сна", "Sleep duration", ["sleep duration trait"]),
    "coffee": ("life", "Потребление кофе", "Coffee consumption", ["coffee consumption measurement", "coffee consumption"]),
    "vitamin_d": ("health", "Уровень витамина D", "Vitamin D level", ["amount of vitamin D"]),
    "ldl": ("health", "ЛПНП-холестерин", "LDL cholesterol", ["low density lipoprotein cholesterol measurement"]),
    "hdl": ("health", "ЛПВП-холестерин", "HDL cholesterol", ["high density lipoprotein cholesterol measurement"]),
    "tg": ("health", "Триглицериды", "Triglycerides", ["triglyceride measurement"]),
    "sbp": ("health", "Систолическое давление", "Systolic blood pressure", ["systolic blood pressure"]),
    "t2d": ("health", "Диабет 2 типа", "Type 2 diabetes", ["type 2 diabetes mellitus"]),
    "cad": ("health", "Ишемическая болезнь сердца", "Coronary artery disease", ["coronary artery disorder"]),
    "af": ("health", "Фибрилляция предсердий", "Atrial fibrillation", ["atrial fibrillation"]),
    "urate": ("health", "Мочевая кислота", "Uric acid", ["urate measurement"]),
    "asthma": ("health", "Астма", "Asthma", ["asthma"]),
    "allergy": ("health", "Аллергии (сенная лихорадка, экзема)", "Allergies (hay fever, eczema)", ["allergic disease"]),
    "celiac": ("health", "Целиакия", "Coeliac disease", ["celiac disease"]),
    "ra": ("health", "Ревматоидный артрит", "Rheumatoid arthritis", ["rheumatoid arthritis"]),
    "psoriasis": ("health", "Псориаз", "Psoriasis", ["psoriasis"]),
    "ms": ("health", "Рассеянный склероз", "Multiple sclerosis", ["multiple sclerosis"]),
    "ibd": ("health", "Воспалительные заболевания кишечника", "Inflammatory bowel disease", ["inflammatory bowel disease"]),
    "hypothyroid": ("health", "Гипотиреоз", "Hypothyroidism", ["hypothyroidism"]),
    "migraine": ("health", "Мигрень", "Migraine", ["migraine disorder"]),
    "myopia": ("health", "Близорукость", "Myopia", ["Myopia"]),
}
MIN_HITS = 15


def number(s):
    try:
        return float(s)
    except ValueError:
        return None


def sample_size(text):
    return sum(int(x.replace(",", "")) for x in re.findall(r"[\d,]{2,}", text or "") if x.replace(",", "").isdigit())


def ensembl(ids, cache_path, batch=25, threads=4):
    """Forward-strand alleles and 1000 Genomes EUR/FIN frequencies, cached on disk."""
    from concurrent.futures import ThreadPoolExecutor
    cache = json.loads(cache_path.read_text()) if cache_path.exists() else {}
    todo = [i for i in ids if i not in cache]

    def fetch(chunk):
        req = urllib.request.Request("https://rest.ensembl.org/variation/homo_sapiens?pops=1",
                                     data=json.dumps({"ids": chunk}).encode(),
                                     headers={"Content-Type": "application/json", "Accept": "application/json"})
        for attempt in range(6):
            try:
                return chunk, json.load(urllib.request.urlopen(req, timeout=180))
            except Exception:  # noqa: BLE001 - retry rate limits and timeouts
                time.sleep(5 * (attempt + 1))
        return chunk, {}

    chunks = [todo[k:k + batch] for k in range(0, len(todo), batch)]
    with ThreadPoolExecutor(threads) as ex:
        for n, (chunk, data) in enumerate(ex.map(fetch, chunks), 1):
            for rs in chunk:
                d = data.get(rs)
                if not d:
                    continue  # not cached: retried on the next run
                m = next((m for m in d.get("mappings", []) if m.get("assembly_name") == "GRCh38"), (d.get("mappings") or [None])[0])
                freqs = defaultdict(dict)
                for p in d.get("populations", []):
                    pop = p["population"]
                    if pop in ("1000GENOMES:phase_3:EUR", "1000GENOMES:phase_3:FIN"):
                        freqs[pop.split(":")[-1]][p["allele"]] = p["frequency"]
                cache[rs] = {"alleles": (m or {}).get("allele_string", "").split("/"), "freq": freqs}
            if n % 10 == 0 or n == len(chunks):
                cache_path.write_text(json.dumps(cache))
                print(f"   Ensembl: {n}/{len(chunks)} batches", flush=True)
    return cache


SCALE = {tid: "risk" for tid in ["t2d", "cad", "af", "asthma", "allergy", "celiac", "ra", "psoriasis", "ms", "ibd",
                                  "hypothyroid", "migraine", "myopia"]}
SCALE.update({"menarche": "timing", "menopause": "timing", "chronotype": "chronotype"})


def read_genotypes(path):
    """rsID -> (chrom, GRCh37 position, genotype or "") for autosomal rows of a raw file."""
    out = {}
    with open(path) as f:
        for rec in csv.DictReader(line for line in f if not line.startswith("#")):
            if rec["CHROMOSOME"].isdigit():
                out[rec["RSID"]] = (int(rec["CHROMOSOME"]), int(rec["POSITION"]), rec["RESULT"] if rec["RESULT"] not in ("--", "") else "")
    return out


def read_catalog(path):
    wanted = {name: tid for tid, (_c, _r, _e, names) in TRAITS.items() for name in names}
    by_study = defaultdict(lambda: defaultdict(list))
    meta_study = {}
    with open(path, encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            tid = wanted.get(row["MAPPED_TRAIT"])
            if not tid:
                continue
            p = number(row["P-VALUE"])
            eff = number(row["OR or BETA"])
            m = re.match(r"^(rs\d+)-([ACGT])$", row["STRONGEST SNP-RISK ALLELE"].strip())
            if p is None or p > 5e-8 or eff is None or not m or eff == 0:
                continue
            ci = row["95% CI (TEXT)"].lower()
            is_beta = "increase" in ci or "decrease" in ci or "unit" in ci or eff < 0
            if is_beta:
                if "decrease" in ci:
                    w = -abs(eff)
                elif "increase" in ci:
                    w = abs(eff)
                else:
                    continue  # a beta without a stated direction is not usable
            else:
                w = math.log(eff)
            acc = row["STUDY ACCESSION"]
            by_study[tid][acc].append({"rs": m[1], "allele": m[2], "w": w, "p": p})
            meta_study[acc] = {"author": row["FIRST AUTHOR"], "date": row["DATE"], "pmid": row["PUBMEDID"],
                               "trait": row["DISEASE/TRAIT"], "n": sample_size(row["INITIAL SAMPLE SIZE"]),
                               "kind": "beta" if is_beta else "OR"}
    return by_study, meta_study


def build_definitions(by_study, meta_study, chip, cache_path):
    """Score definitions from chip content only (positions), never from genotypes."""
    choice = {}
    for tid, studies in by_study.items():
        ok = {a: v for a, v in studies.items() if len({h["rs"] for h in v}) >= MIN_HITS}
        if ok:
            choice[tid] = max(ok, key=lambda a: (len({h["rs"] for h in ok[a] if h["rs"] in chip}), meta_study[a]["n"]))
    ids = sorted({h["rs"] for tid, acc in choice.items() for h in by_study[tid][acc] if h["rs"] in chip})
    print(f"traits with a usable study: {len(choice)} of {len(TRAITS)}; SNPs to harmonise: {len(ids)}", flush=True)
    ens = ensembl(ids, cache_path)
    defs = []
    for tid in TRAITS:
        if tid not in choice:
            continue
        acc = choice[tid]
        hits = sorted(by_study[tid][acc], key=lambda h: h["p"])
        kept, snps, dropped = [], [], defaultdict(int)
        for h in hits:
            if h["rs"] not in chip:
                dropped["not on the chip"] += 1
                continue
            e = ens.get(h["rs"])
            if not e or len(e["alleles"]) < 2:
                dropped["no Ensembl record"] += 1
                continue
            alleles = set(e["alleles"])
            if len(alleles) == 2 and alleles in ({"A", "T"}, {"C", "G"}):
                dropped["strand-ambiguous"] += 1
                continue
            a = h["allele"]
            if a not in alleles:
                if COMPLEMENT[a] in alleles:
                    a = COMPLEMENT[a]
                else:
                    dropped["allele mismatch"] += 1
                    continue
            c, pos, _g = chip[h["rs"]]
            if any(k[0] == c and abs(k[1] - pos) < 500_000 for k in kept):
                dropped["within 500 kb of a stronger hit"] += 1
                continue
            fe = e["freq"].get("EUR", {}).get(a)
            ff = e["freq"].get("FIN", {}).get(a)
            if fe is None:
                dropped["no EUR frequency"] += 1
                continue
            kept.append((c, pos))
            snps.append([h["rs"], c, pos, a, round(h["w"], 6), round(fe, 4), round(ff if ff is not None else fe, 4),
                         "".join(sorted(alleles))])
        if len(snps) < 5:
            continue
        cat, ru, en, _names = TRAITS[tid]
        defs.append({"id": tid, "category": cat, "ru": ru, "en": en, "scale": SCALE.get(tid, "level"),
                     "study": {**meta_study[acc], "accession": acc}, "hits_in_study": len({h["rs"] for h in hits}),
                     "dropped": dict(dropped), "snps": snps})
    return defs


def score(defs, genotypes):
    """Score a genome; SNPs missing from it, or with alleles that do not match, are skipped
    and the reference distribution is computed over the SNPs actually used."""
    results = {}
    for d in defs:
        S = mu_e = var_e = mu_f = var_f = 0.0
        used = 0
        for rs, _c, _pos, a, w, fe, ff, alleles in d["snps"]:
            g = genotypes.get(rs, (None, None, ""))[2]
            if not g or not set(g) <= set(alleles):
                continue
            used += 1
            S += w * g.count(a)
            mu_e += 2 * fe * w
            var_e += 2 * fe * (1 - fe) * w * w
            mu_f += 2 * ff * w
            var_f += 2 * ff * (1 - ff) * w * w
        if used < 5:
            continue
        out = {}
        for ref, mu, var in (("eur", mu_e, var_e), ("fin", mu_f, var_f)):
            z = (S - mu) / math.sqrt(var) if var > 0 else 0.0
            out[ref] = {"z": z, "pct": 0.5 * (1 + math.erf(z / math.sqrt(2)))}
        results[d["id"]] = {"category": d["category"], "ru": d["ru"], "en": d["en"], "study": d["study"],
                            "hits_in_study": d["hits_in_study"], "used": used, "dropped": d["dropped"], **out}
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalog", required=True)
    ap.add_argument("--chip", required=True, help="raw file whose SNP list defines the chip content")
    ap.add_argument("--export", help="write score definitions for the app (no genotypes)")
    ap.add_argument("--target", help="raw file to score")
    ap.add_argument("--out", help="personal results (keep under data/)")
    args = ap.parse_args()
    by_study, meta_study = read_catalog(args.catalog)
    defs = build_definitions(by_study, meta_study, read_genotypes(args.chip), Path(args.catalog).parent / "ensembl_cache.json")
    if args.export:
        Path(args.export).write_text(json.dumps({"source": "GWAS Catalog", "traits": defs}, ensure_ascii=False, separators=(",", ":")))
        print(f"definitions for {len(defs)} traits, {sum(len(d['snps']) for d in defs)} SNPs -> {args.export}")
    if args.target:
        results = score(defs, read_genotypes(args.target))
        for tid, r in results.items():
            print(f"{r['ru']:40} {r['used']:4}/{r['hits_in_study']:5} SNPs  EUR {r['eur']['pct']:5.0%}  FIN {r['fin']['pct']:5.0%}")
        if args.out:
            Path(args.out).write_text(json.dumps(results, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
