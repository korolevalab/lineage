"""Genome-wide imputation of one raw DNA file with Beagle 5 and the 1000 Genomes panel.

    python3 -I pipeline/impute.py --target data/raw/MyHeritage_raw_dna_data.csv --out data/derived/imputed

REF/ALT come from the AADR SNP lists (2M, 1240k and Human Origins panels; allele 1 is the
hg19 reference allele, checked against the human reference genome entry in AADR), and
for the remaining chip SNPs from Ensembl GRCh37 (pipeline/alleles_ensembl.py).
Beagle needs both alleles of every target marker; SNPs outside these lists are left out,
which costs little since the panel carries ~37 million markers anyway. Each chromosome is
imputed on its own; the output is one VCF per chromosome with dosages (DS) and
genotype probabilities (GP). Everything stays under data/.
"""

import argparse
import csv
import gzip
import subprocess
from pathlib import Path

AADR = ["data/ref/aadr/v66.p1_2M.aadr.patch.PUB.snp", "data/ref/aadr/v66.p1_1240K.aadr.patch.PUB.snp",
        "data/ref/aadr/v66.p1_HO.aadr.patch.PUB.snp"]
IMP = Path("data/ref/imputation")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--chroms", default="1-22")
    args = ap.parse_args()
    a, b = map(int, args.chroms.split("-"))
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    user = {}
    with open(args.target) as f:
        for rec in csv.DictReader(line for line in f if not line.startswith("#")):
            if rec["CHROMOSOME"].isdigit() and rec["RESULT"] not in ("--", ""):
                user[(int(rec["CHROMOSOME"]), int(rec["POSITION"]))] = (rec["RSID"], rec["RESULT"])
    alleles = {}
    for fn in AADR:
        for line in open(fn):
            _r, c, _g, p, a1, a2 = line.split()
            if c.isdigit():
                alleles.setdefault((int(c), int(p)), (a1, a2))
    ens = IMP / "alleles_ensembl.json"
    if ens.exists():
        import json
        for _rs, v in json.loads(ens.read_text()).items():
            if not v:
                continue
            c, p, s = v
            parts = s.split("/")
            if len(parts) < 2 or any(len(x) != 1 or x not in "ACGT" for x in parts):
                continue
            g = user.get((c, p), (None, ""))[1]
            alt = next((x for x in parts[1:] if set(g) <= {parts[0], x}), parts[1])
            alleles.setdefault((c, p), (parts[0], alt))
    for chrom in range(a, b + 1):
        ref = IMP / "ref" / f"chr{chrom}.bref3"
        target = out / f"target.chr{chrom}.vcf.gz"
        n = 0
        with gzip.open(target, "wt") as f:
            f.write("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
            f.write(f"##contig=<ID={chrom}>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPERSON\n")
            for (c, pos) in sorted(k for k in user if k[0] == chrom):
                if (c, pos) not in alleles:
                    continue
                r, alt = alleles[(c, pos)]
                rs, g = user[(c, pos)]
                if not set(g) <= {r, alt}:
                    continue
                k = sum(x == alt for x in g)
                f.write(f"{c}\t{pos}\t{rs}\t{r}\t{alt}\t.\tPASS\t.\tGT\t{['0/0', '0/1', '1/1'][k]}\n")
                n += 1
        res = subprocess.run(["java", "-Xmx10g", "-jar", str(IMP / "beagle.jar"), f"gt={target}", f"ref={ref}",
                              f"map={IMP / f'plink.chr{chrom}.GRCh37.map'}", f"out={out / f'chr{chrom}'}",
                              "impute=true", "gp=true", "nthreads=8"], capture_output=True, text=True)
        log = (out / f"chr{chrom}.log").read_text() if (out / f"chr{chrom}.log").exists() else res.stderr
        # the last "Study markers" line is the whole chromosome (earlier ones are per window)
        study = ([line.split(":")[1].strip() for line in log.splitlines() if "Study" in line and "markers" in line] or ["?"])[-1]
        print(f"chr{chrom}: {n} target SNPs written, Beagle used {study}; exit {res.returncode}", flush=True)
        if res.returncode:
            print(res.stderr[-2000:])
            break


if __name__ == "__main__":
    main()
