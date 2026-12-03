"""Write app/model/traits.json: traits read from single, well-replicated variants.

    python3 -I pipeline/traits.py --chip data/raw/MyHeritage_raw_dna_data.csv \
        --ensembl data/ref/traits/ensembl.json --out app/model/traits.json

Alleles are on the forward strand of GRCh37, the strand consumer files report. Each
trait allele was checked against 1000 Genomes frequencies from Ensembl (the trait allele
must have the known population pattern, e.g. the lactase persistence allele common in
northern Europe and absent in East Asia). The chip file only supplies GRCh37 positions.
Only non-medical traits are listed; disease risks are deliberately left out.
"""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import rawfile  # noqa: E402

# Each trait: SNPs with the counted allele; "calls" maps the count (or a key computed in
# the app) to a short verdict; "note" says how strong the link is.
TRAITS = [
    {
        "id": "lactase", "snps": [["rs4988235", "A"]], "rule": "dominant",
        "ru": {"title": "Молоко во взрослом возрасте", "allele": "аллель сохранения лактазы",
               "calls": {"0": "Лактаза у взрослых, скорее всего, снижается: большие порции молока могут плохо усваиваться.",
                         "1": "Лактаза, скорее всего, сохраняется: одной копии варианта достаточно.",
                         "2": "Лактаза, скорее всего, сохраняется: две копии варианта."},
               "note": "Вариант LCT −13910 C>T объясняет почти всю переносимость молока у европейцев. В Африке и на Ближнем Востоке есть другие варианты, этот тест их не видит."},
        "en": {"title": "Milk in adulthood", "allele": "lactase persistence allele",
               "calls": {"0": "Lactase probably declines in adulthood: large amounts of milk may be poorly digested.",
                         "1": "Lactase is probably kept: one copy of the variant is enough.",
                         "2": "Lactase is probably kept: two copies of the variant."},
               "note": "The LCT −13910 C>T variant explains nearly all milk tolerance in Europeans. Other variants exist in Africa and the Middle East, and this test does not see them."},
    },
    {
        "id": "eyes", "snps": [["rs12913832", "G"]], "rule": "count",
        "ru": {"title": "Цвет глаз", "allele": "аллель светлых глаз (HERC2)",
               "calls": {"0": "Чаще всего карие глаза.", "1": "Чаще карие, зелёные или смешанные; голубые бывают реже.",
                         "2": "Чаще всего голубые или серые глаза."},
               "note": "HERC2 rs12913832 — главный известный фактор голубых и карих глаз, он управляет работой гена OCA2. Зелёные и смешанные оттенки зависят от многих других вариантов, поэтому предсказываются плохо."},
        "en": {"title": "Eye colour", "allele": "light-eye allele (HERC2)",
               "calls": {"0": "Most often brown eyes.", "1": "Most often brown, green or mixed; blue is less common.",
                         "2": "Most often blue or grey eyes."},
               "note": "HERC2 rs12913832 is the main known factor for blue versus brown eyes; it controls the OCA2 gene. Green and mixed shades depend on many other variants and are poorly predicted."},
    },
    {
        "id": "skin", "snps": [["rs1426654", "A"], ["rs16891982", "G"]], "rule": "sum",
        "ru": {"title": "Пигментация кожи", "allele": "аллель светлой кожи SLC24A5 A111T",
               "calls": {"0": "Ни одного из двух главных европейских аллелей светлой кожи.", "1": "Один из четырёх возможных аллелей светлой кожи.",
                         "2": "Два из четырёх аллелей светлой кожи.", "3": "Три из четырёх аллелей светлой кожи.",
                         "4": "Все четыре копии: типичная для Европы картина, светлая кожа."},
               "note": "SLC24A5 A111T и SLC45A2 L374F распространились в Европе за последние 8000 лет. Цвет кожи зависит и от многих других генов."},
        "en": {"title": "Skin pigmentation", "allele": "light-skin allele SLC24A5 A111T",
               "calls": {"0": "Neither of the two main European light-skin alleles.", "1": "One of four possible light-skin alleles.",
                         "2": "Two of four light-skin alleles.", "3": "Three of four light-skin alleles.",
                         "4": "All four copies: the typical European picture, light skin."},
               "note": "SLC24A5 A111T and SLC45A2 L374F spread across Europe over the last 8,000 years. Skin colour also depends on many other genes."},
    },
    {
        "id": "earwax", "snps": [["rs17822931", "T"]], "rule": "recessive",
        "ru": {"title": "Ушная сера и запах пота", "allele": "аллель сухой серы (ABCC11)",
               "calls": {"0": "Влажная ушная сера и обычный запах пота.", "1": "Влажная ушная сера: одной копии сухого варианта мало.",
                         "2": "Сухая ушная сера и слабый запах пота, как у большинства жителей Восточной Азии."},
               "note": "Один из немногих признаков, который почти полностью определяет одна замена в ABCC11."},
        "en": {"title": "Earwax and sweat odour", "allele": "dry-earwax allele (ABCC11)",
               "calls": {"0": "Wet earwax and ordinary sweat odour.", "1": "Wet earwax: one copy of the dry variant is not enough.",
                         "2": "Dry earwax and weak sweat odour, as in most East Asians."},
               "note": "One of the few traits set almost entirely by a single change in ABCC11."},
    },
    {
        "id": "alcohol_flush", "snps": [["rs671", "A"]], "rule": "count",
        "ru": {"title": "Покраснение от алкоголя", "allele": "вариант ALDH2*2",
               "calls": {"0": "Обычная работа ALDH2: покраснения от спиртного из-за этого гена не будет.",
                         "1": "Одна копия ALDH2*2: после спиртного лицо краснеет, учащается пульс.",
                         "2": "Две копии ALDH2*2: даже небольшая доза спиртного вызывает сильную реакцию."},
               "note": "ALDH2*2 почти не даёт разлагать ацетальдегид. Вариант распространён в Восточной Азии и почти не встречается в Европе."},
        "en": {"title": "Alcohol flush", "allele": "ALDH2*2 variant",
               "calls": {"0": "Normal ALDH2: this gene will not cause a flush after drinking.",
                         "1": "One copy of ALDH2*2: the face flushes and the pulse rises after drinking.",
                         "2": "Two copies of ALDH2*2: even a small drink causes a strong reaction."},
               "note": "ALDH2*2 barely breaks down acetaldehyde. It is common in East Asia and almost absent in Europe."},
    },
    {
        "id": "alcohol_speed", "snps": [["rs1229984", "T"]], "rule": "count",
        "ru": {"title": "Скорость окисления спирта", "allele": "быстрый вариант ADH1B*2",
               "calls": {"0": "Обычная скорость превращения спирта в ацетальдегид.",
                         "1": "Одна копия быстрого ADH1B*2: ацетальдегид накапливается быстрее, спиртное переносится хуже.",
                         "2": "Две копии быстрого ADH1B*2: спиртное переносится заметно хуже."},
               "note": "ADH1B*2 частый в Восточной Азии и у части народов Ближнего Востока, редкий в Европе."},
        "en": {"title": "Alcohol oxidation speed", "allele": "fast ADH1B*2 variant",
               "calls": {"0": "Ordinary speed of turning alcohol into acetaldehyde.",
                         "1": "One copy of the fast ADH1B*2: acetaldehyde builds up faster and alcohol is tolerated worse.",
                         "2": "Two copies of the fast ADH1B*2: alcohol is tolerated noticeably worse."},
               "note": "ADH1B*2 is common in East Asia and in some Middle Eastern peoples, rare in Europe."},
    },
    {
        "id": "bitter", "snps": [["rs713598", "G"], ["rs1726866", "G"], ["rs10246939", "C"]], "rule": "haplotype",
        "ru": {"title": "Горький вкус", "allele": "аллель гаплотипа PAV, чувствительного к горькому",
               "calls": {"0": "AVI/AVI: горечь фенилтиокарбамида почти не чувствуется; брокколи и капуста кажутся мягче.",
                         "1": "PAV/AVI: горечь чувствуется.", "2": "PAV/PAV: горечь чувствуется сильно.",
                         "mixed": "Редкое сочетание вариантов, гаплотип по этим данным точно не определить."},
               "note": "Три замены в рецепторе TAS2R38 дают два частых гаплотипа: чувствительный PAV и нечувствительный AVI. Вкус зависит и от других рецепторов."},
        "en": {"title": "Bitter taste", "allele": "allele of the bitter-tasting PAV haplotype",
               "calls": {"0": "AVI/AVI: the bitterness of PTC is barely tasted; broccoli and cabbage seem milder.",
                         "1": "PAV/AVI: bitterness is tasted.", "2": "PAV/PAV: bitterness is tasted strongly.",
                         "mixed": "A rare combination of variants; the haplotype cannot be read from these data."},
               "note": "Three changes in the TAS2R38 receptor make two common haplotypes, the tasting PAV and the non-tasting AVI. Taste also depends on other receptors."},
    },
    {
        "id": "caffeine", "snps": [["rs762551", "A"]], "rule": "count",
        "ru": {"title": "Кофеин", "allele": "вариант CYP1A2*1F",
               "calls": {"0": "Медленный тип распада кофеина.", "1": "Промежуточный тип распада кофеина.",
                         "2": "Быстрый тип: распад кофеина у тех, кто его регулярно пьёт, ускоряется сильнее."},
               "note": "Связь слабее, чем у остальных признаков: на скорость сильно влияют курение, лекарства и привычка."},
        "en": {"title": "Caffeine", "allele": "CYP1A2*1F variant",
               "calls": {"0": "Slow caffeine breakdown type.", "1": "Intermediate caffeine breakdown type.",
                         "2": "Fast type: caffeine breakdown speeds up more in regular drinkers."},
               "note": "A weaker link than the other traits: smoking, medication and habit change the speed a lot."},
    },
    {
        "id": "edar", "snps": [["rs3827760", "G"]], "rule": "count",
        "ru": {"title": "Толщина волос (EDAR)", "allele": "вариант EDAR 370A",
               "calls": {"0": "Вариант EDAR 370A отсутствует, как почти у всех европейцев.", "1": "Одна копия EDAR 370A: волосы, скорее всего, толще среднего европейского.",
                         "2": "Две копии EDAR 370A: толстые прямые волосы, как у большинства жителей Восточной Азии."},
               "note": "EDAR 370A возник в Восточной Азии около 30 000 лет назад. Он утолщает волосы и меняет форму резцов и число потовых желёз."},
        "en": {"title": "Hair thickness (EDAR)", "allele": "EDAR 370A variant",
               "calls": {"0": "No EDAR 370A, as in nearly all Europeans.", "1": "One copy of EDAR 370A: hair probably thicker than the European average.",
                         "2": "Two copies of EDAR 370A: thick straight hair, as in most East Asians."},
               "note": "EDAR 370A arose in East Asia about 30,000 years ago. It thickens hair and changes incisor shape and sweat gland numbers."},
    },
    {
        "id": "red_hair", "snps": [["rs1805008", "T"], ["rs1805009", "C"]], "rule": "sum",
        "ru": {"title": "Рыжие волосы и веснушки (MC1R)", "allele": "вариант MC1R R160W",
               "calls": {"0": "Сильных вариантов MC1R среди проверенных нет.", "1": "Одна копия сильного варианта MC1R: веснушки и светлая кожа, склонная к ожогу, вероятнее; рыжина обычно не проявляется.",
                         "2": "Две копии сильных вариантов MC1R: рыжие волосы вероятны."},
               "note": "Проверены два из трёх главных вариантов: R151C (rs1805007) в выгрузке MyHeritage нет."},
        "en": {"title": "Red hair and freckles (MC1R)", "allele": "MC1R R160W variant",
               "calls": {"0": "No strong MC1R variant among those checked.", "1": "One copy of a strong MC1R variant: freckles and burn-prone fair skin are more likely; red hair usually does not show.",
                         "2": "Two copies of strong MC1R variants: red hair is likely."},
               "note": "Two of the three main variants are checked: R151C (rs1805007) is often missing from raw data files."},
    },
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chip", required=True)
    ap.add_argument("--ensembl", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    ens = json.loads(Path(args.ensembl).read_text())
    # GRCh37 positions from the chip file (positions only; rsIDs are read from the CSV)
    pos = {}
    import csv
    with open(args.chip) as f:
        for rec in csv.DictReader(line for line in f if not line.startswith("#")):
            pos[rec["RSID"]] = [int(rec["CHROMOSOME"]), int(rec["POSITION"])] if rec["CHROMOSOME"].isdigit() else None
    out = []
    for t in TRAITS:
        snps = []
        for rs, allele in t["snps"]:
            fr = ens[rs]["freqs"]
            snps.append({"rsid": rs, "allele": allele, "pos37": pos.get(rs),
                         "freq": {k: fr.get(k, {}).get(allele, 0.0) for k in ("CEU", "FIN", "EAS", "AFR")}})
        out.append({**t, "snps": snps})
    Path(args.out).write_text(json.dumps(out, ensure_ascii=False, separators=(",", ":")))
    print(f"{len(out)} traits written")


if __name__ == "__main__":
    main()
