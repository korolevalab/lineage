"""Write app/model/pgx.json: pharmacogenomic genes for the app (measured variants only).

    python3 -I pipeline/pgx_app.py --variants data/ref/imputation/pgx_variants.json --out app/model/pgx.json

The app cannot impute, so a gene is called only from variants present in the uploaded
file; a gene whose key variant is missing is shown as "not determined". Variant alleles
are forward-strand GRCh37 and were checked against Ensembl and 1000 Genomes frequencies.
"""

import argparse
import json
from pathlib import Path

GENES = [
    {"id": "CYP2C19", "rule": "cyp2c19", "variants": [["rs4244285", "A", "*2"], ["rs4986893", "A", "*3"], ["rs12248560", "T", "*17"]],
     "ru": {"what": "Активирует клопидогрел, разрушает многие антидепрессанты (циталопрам, эсциталопрам, сертралин), омепразол и вориконазол."},
     "en": {"what": "Activates clopidogrel; breaks down many antidepressants (citalopram, escitalopram, sertraline), omeprazole and voriconazole."}},
    {"id": "CYP2C9", "rule": "cyp2c9", "variants": [["rs1799853", "T", "*2"], ["rs1057910", "C", "*3"]],
     "ru": {"what": "Разрушает варфарин, фенитоин и многие обезболивающие группы НПВС: целекоксиб, ибупрофен, мелоксикам."},
     "en": {"what": "Breaks down warfarin, phenytoin and many NSAID painkillers: celecoxib, ibuprofen, meloxicam."}},
    {"id": "VKORC1", "rule": "vkorc1", "variants": [["rs9923231", "T", "−1639A"]],
     "ru": {"what": "Мишень варфарина: от варианта зависит, какая доза нужна."},
     "en": {"what": "Warfarin's target: the variant shapes the dose needed."}},
    {"id": "SLCO1B1", "rule": "slco1b1", "variants": [["rs4149056", "C", "c.521C"]],
     "ru": {"what": "Переносит статины в печень. При сниженной функции симвастатин чаще вызывает боли в мышцах."},
     "en": {"what": "Carries statins into the liver; with reduced function simvastatin more often causes muscle pain."}},
    {"id": "TPMT", "rule": "tpmt", "variants": [["rs1800460", "T", "*3B"], ["rs1142345", "C", "*3C"], ["rs1800462", "G", "*2"]],
     "ru": {"what": "Разрушает тиопурины: азатиоприн, меркаптопурин, тиогуанин. При медленном типе дозы снижают."},
     "en": {"what": "Breaks down thiopurines: azathioprine, mercaptopurine, thioguanine; slow types need lower doses."}},
    {"id": "NUDT15", "rule": "simple", "variants": [["rs116855232", "T", "*3"]],
     "ru": {"what": "Тоже влияет на переносимость тиопуринов; вариант частый в Восточной Азии."},
     "en": {"what": "Also shapes thiopurine tolerance; the variant is common in East Asia."}},
    {"id": "DPYD", "rule": "dpyd", "variants": [["rs3918290", "T", "*2A"], ["rs55886062", "C", "*13"], ["rs67376798", "A", "c.2846T"], ["rs75017182", "C", "HapB3"]],
     "ru": {"what": "Разрушает фторурацил и капецитабин. При сниженной функции эти препараты дают тяжёлые побочные эффекты."},
     "en": {"what": "Breaks down fluorouracil and capecitabine; with reduced function they cause severe side effects."}},
    {"id": "CYP3A5", "rule": "cyp3a5", "variants": [["rs776746", "C", "*3"]],
     "ru": {"what": "Влияет на дозу такролимуса. У большинства европейцев ген не работает, это норма."},
     "en": {"what": "Shapes the tacrolimus dose; in most Europeans the gene is inactive, which is normal."}},
    {"id": "UGT1A1", "rule": "simple", "variants": [["rs887829", "T", "*80 (≈ *28)"]],
     "ru": {"what": "Выводит билирубин и иринотекан. Две копии варианта — синдром Жильбера: безвредное повышение билирубина."},
     "en": {"what": "Clears bilirubin and irinotecan; two copies of the variant mean Gilbert's syndrome, a harmless rise in bilirubin."}},
    {"id": "HLA-B*57:01", "rule": "carrier", "variants": [["rs2395029", "G", "B*57:01"]],
     "ru": {"what": "Носители этого варианта HLA опасно реагируют на абакавир. Здесь он читается по сцепленному SNP, точный ответ даёт HLA-типирование."},
     "en": {"what": "Carriers of this HLA type react dangerously to abacavir; here it is read through a linked SNP, HLA typing gives the exact answer."}},
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--variants", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    info = json.loads(Path(args.variants).read_text())
    for g in GENES:
        g["variants"] = [[rs, allele, label, int(info[rs]["chrom"]), int(info[rs]["pos"]), info[rs]["eur"].get(allele, 0.0)]
                         for rs, allele, label in g["variants"]]
    Path(args.out).write_text(json.dumps({"genes": GENES}, ensure_ascii=False, separators=(",", ":")))
    print(f"{len(GENES)} genes written")


if __name__ == "__main__":
    main()
