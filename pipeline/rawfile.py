"""Parse consumer raw DNA files (MyHeritage, FTDNA, 23andMe, AncestryDNA, LivingDNA).

Every format reduces to rows of (chromosome, position, genotype) on the forward
strand of GRCh37. This mirrors the parser in app/js/parse.js; the two are checked
against each other in pipeline/check_app.py.
"""

import csv
import io
import re
import zipfile

CHROM = {str(i): i for i in range(1, 23)} | {"X": 23, "23": 23, "Y": 24, "24": 24, "XY": 25, "25": 25, "MT": 26, "26": 26, "M": 26}


def open_text(path):
    if str(path).lower().endswith(".zip"):
        with zipfile.ZipFile(path) as z:
            name = next(n for n in z.namelist() if not n.endswith("/"))
            return z.read(name).decode("utf-8-sig", "replace")
    with open(path, encoding="utf-8-sig", errors="replace") as f:
        return f.read()


def parse(text):
    """Return (rows, info). rows: list of (chrom:int, pos:int, genotype:str of 2 letters or '')."""
    rows, header, fmt = [], [], None
    for line in io.StringIO(text):
        line = line.strip()
        if not line:
            continue
        if line.startswith("#"):
            header.append(line)
            continue
        parts = next(csv.reader([line], delimiter="," if "," in line and "\t" not in line else "\t"))
        parts = [p.strip().strip('"') for p in parts]
        if parts[0].lower() in ("rsid", "snp", "name"):
            fmt = "ancestry" if len(parts) >= 5 and parts[3].lower() == "allele1" else "csv"
            continue
        if len(parts) >= 5 and (fmt == "ancestry" or (fmt is None and len(parts[3]) == 1 and len(parts[4]) == 1)):
            geno = parts[3] + parts[4]
        elif len(parts) >= 4:
            geno = parts[3]
        else:
            continue
        chrom = CHROM.get(parts[1].upper().removeprefix("CHR"))
        if chrom is None or not parts[2].isdigit():
            continue
        geno = geno.upper().replace("0", "-")
        if len(geno) == 1 and geno in "ACGT":
            geno = geno * 2  # haploid calls on X/Y/MT in some formats
        rows.append((chrom, int(parts[2]), geno if re.fullmatch(r"[ACGT]{2}", geno) else ""))
    build = None
    joined = " ".join(header).lower()
    if re.search(r"build ?37|grch37|hg19|build37", joined):
        build = 37
    elif re.search(r"build ?38|grch38|hg38|build38", joined):
        build = 38
    return rows, {"build": build, "header": header[:12]}
