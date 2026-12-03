"""Pharmacogenomics from a raw DNA file, with regional imputation for missing variants.

    python3 -I pipeline/pgx.py --target data/raw/MyHeritage_raw_dna_data.csv \
        --variants data/ref/imputation/pgx_variants.json --out data/derived/pgx.json

Variants the file lacks are imputed with Beagle 5 from the 1000 Genomes phase 3 panel,
over a 3 Mb window around each gene: the reference slice is read remotely through its
tabix index, so only those megabases are downloaded. The same run also hides the
variants the file does contain, one window at a time, and imputes them blind: their
agreement with the measured genotypes shows how far the imputed calls can be trusted.

Phenotypes follow CPIC allele function and activity scores in a simplified form
(unphased genotypes, common star alleles only). This is educational, not a basis for
changing any medication; clinically, pharmacogenetic results are confirmed by a lab test.
"""

import argparse
import csv
import gzip
import json
import subprocess
from pathlib import Path

REF_URL = "https://bochet.gcc.biostat.washington.edu/beagle/1000_Genomes_phase3_v5a/b37.vcf/chr{c}.1kg.phase3.v5a.vcf.gz"
WINDOWS = {"CYP2C": (10, 95_000_000, 98_300_000), "VKORC1": (16, 29_600_000, 32_600_000),
           "DPYD": (1, 96_000_000, 99_800_000), "SLCO1B1": (12, 19_800_000, 22_900_000),
           "TPMT": (6, 16_600_000, 19_700_000), "UGT1A1": (2, 233_100_000, 236_200_000),
           "CYP3A5": (7, 97_700_000, 100_800_000)}
# rsID: (gene window, variant allele on the forward strand)
VARIANTS = {
    "rs4244285": ("CYP2C", "A"), "rs4986893": ("CYP2C", "A"), "rs12248560": ("CYP2C", "T"),
    "rs1799853": ("CYP2C", "T"), "rs1057910": ("CYP2C", "C"), "rs9923231": ("VKORC1", "T"),
    "rs4149056": ("SLCO1B1", "C"), "rs1800460": ("TPMT", "T"), "rs1142345": ("TPMT", "C"), "rs1800462": ("TPMT", "G"),
    "rs3918290": ("DPYD", "T"), "rs67376798": ("DPYD", "A"), "rs55886062": ("DPYD", "C"), "rs75017182": ("DPYD", "C"),
    "rs776746": ("CYP3A5", "C"), "rs887829": ("UGT1A1", "T"),
}
DIR = Path("data/ref/imputation")
GP_MIN = 0.95


def run(cmd):
    subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)


def ref_slice(name):
    c, a, b = WINDOWS[name]
    out = DIR / "slices" / f"{name}.vcf.gz"
    out.parent.mkdir(parents=True, exist_ok=True)
    if not out.exists():
        run(["bcftools", "view", "-r", f"{c}:{a}-{b}", "-v", "snps", "-m2", "-M2", "-Oz", "-o", str(out), REF_URL.format(c=c)])
        run(["bcftools", "index", "-f", str(out)])
    return out


def ref_alleles(path):
    alleles = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            c, pos, rs, ref, alt = line.split("\t", 5)[:5]
            alleles[int(pos)] = (ref, alt, rs)
    return alleles


def write_target(genos, alleles, chrom, path, hide=()):
    """VCF of the person's genotypes on the panel's REF/ALT; SNPs in `hide` are left out."""
    n = 0
    with gzip.open(path, "wt") as f:
        f.write("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
        f.write(f"##contig=<ID={chrom}>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPERSON\n")
        for pos in sorted(genos):
            if pos not in alleles:
                continue
            ref, alt, rs = alleles[pos]
            if rs in hide:
                continue
            g = genos[pos]
            if not set(g) <= {ref, alt}:
                continue
            k = sum(x == alt for x in g)
            f.write(f"{chrom}\t{pos}\t{rs}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{['0/0', '0/1', '1/1'][k]}\n")
            n += 1
    return n


def beagle(target, ref, chrom, out):
    run(["java", "-Xmx6g", "-jar", str(DIR / "beagle.jar"), f"gt={target}", f"ref={ref}",
         f"map={DIR / f'plink.chr{chrom}.GRCh37.map'}", f"out={out}", "impute=true", "gp=true", "nthreads=8"])
    calls = {}
    with gzip.open(f"{out}.vcf.gz", "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            p = line.rstrip("\n").split("\t")
            info = dict(kv.split("=") if "=" in kv else (kv, True) for kv in p[7].split(";"))
            fmt = dict(zip(p[8].split(":"), p[9].split(":")))
            gp = [float(x) for x in fmt.get("GP", "0,0,0").split(",")]
            calls[p[2]] = {"pos": int(p[1]), "ref": p[3], "alt": p[4], "gt": fmt["GT"], "ds": float(fmt.get("DS", 0)),
                           "gp": gp, "dr2": float(info.get("DR2", 1)), "imputed": "IMP" in info}
    return calls


def phenotypes(calls):
    """Variant-allele counts -> simplified CPIC phenotypes. None where a call is missing."""
    def n(rs):
        c = calls.get(rs)
        return None if c is None or c["count"] is None else c["count"]
    out = {}
    lof, c17 = n("rs4244285"), n("rs12248560")
    c3 = n("rs4986893")
    if None not in (lof, c17, c3):
        nl = lof + c3
        out["CYP2C19"] = ["normal", "rapid", "ultrarapid"][min(c17, 2)] if nl == 0 else "intermediate" if nl == 1 else "poor"
    c2, c3b = n("rs1799853"), n("rs1057910")
    if None not in (c2, c3b):
        score = 2 - 0.5 * c2 - 1.0 * c3b
        out["CYP2C9"] = "normal" if score >= 2 else "intermediate" if score >= 1 else "poor"
        out["CYP2C9_score"] = score
    v = n("rs9923231")
    if v is not None:
        out["VKORC1"] = ["typical", "increased", "high"][v]
    s = n("rs4149056")
    if s is not None:
        out["SLCO1B1"] = ["normal", "decreased", "poor"][s]
    t3b, t3c, t2 = n("rs1800460"), n("rs1142345"), n("rs1800462")
    if None not in (t3b, t3c, t2):
        bad = max(t3b, t3c) + t2
        out["TPMT"] = ["normal", "intermediate", "poor"][min(bad, 2)]
    d = [n(x) for x in ("rs3918290", "rs55886062", "rs67376798", "rs75017182")]
    if None not in d:
        score = 2 - 1.0 * d[0] - 1.0 * d[1] - 0.5 * d[2] - 0.5 * d[3]
        out["DPYD"] = "normal" if score >= 2 else "intermediate" if score >= 1 else "poor"
        out["DPYD_score"] = score
    c = n("rs776746")
    if c is not None:
        out["CYP3A5"] = ["normal", "intermediate", "poor"][c]
    u = n("rs887829")
    if u is not None:
        out["UGT1A1"] = ["normal", "intermediate", "poor"][u]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", required=True)
    ap.add_argument("--variants", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    info = json.loads(Path(args.variants).read_text())
    genos = {}
    with open(args.target) as f:
        for rec in csv.DictReader(line for line in f if not line.startswith("#")):
            if rec["RESULT"] not in ("--", "") and rec["CHROMOSOME"].isdigit():
                genos.setdefault(int(rec["CHROMOSOME"]), {})[int(rec["POSITION"])] = rec["RESULT"]

    calls, check = {}, []
    work = DIR / "work"
    work.mkdir(exist_ok=True)
    for name, (c, a, b) in WINDOWS.items():
        ref = ref_slice(name)
        alleles = ref_alleles(ref)
        in_window = {p: g for p, g in genos.get(c, {}).items() if a <= p <= b}
        here = [rs for rs, (w, _) in VARIANTS.items() if w == name]
        # 1) everything the file has, to impute what it lacks
        nt = write_target(in_window, alleles, c, work / f"{name}.vcf.gz")
        out = beagle(work / f"{name}.vcf.gz", ref, c, work / f"{name}.imp")
        # 2) the file's own PGx variants hidden, to see how well imputation recovers them
        measured = {rs for rs in here if info[rs]["genotyped"] not in ("not on chip", "--")}
        if measured:
            write_target(in_window, alleles, c, work / f"{name}.hide.vcf.gz", hide=measured)
            blind = beagle(work / f"{name}.hide.vcf.gz", ref, c, work / f"{name}.blind")
            for rs in measured:
                truth = info[rs]["genotyped"]
                var = VARIANTS[rs][1]
                bc = blind.get(rs)
                if bc:
                    k = round(bc["ds"]) if bc["alt"] == var else 2 - round(bc["ds"])
                    check.append({"rsid": rs, "truth": truth.count(var), "imputed": k, "gp_max": max(bc["gp"]), "dr2": bc["dr2"]})
        print(f"{name}: {nt} target SNPs in the window", flush=True)
        for rs in here:
            var = VARIANTS[rs][1]
            g = info[rs]["genotyped"]
            if g not in ("not on chip", "--"):
                calls[rs] = {"source": "measured", "genotype": g, "count": g.count(var)}
            elif rs in out:
                o = out[rs]
                k = int(round(o["ds"])) if o["alt"] == var else 2 - int(round(o["ds"]))
                conf = max(o["gp"])
                calls[rs] = {"source": "imputed", "count": k if conf >= GP_MIN else None, "best_count": k,
                             "gp_max": conf, "dr2": o["dr2"], "ds_variant": o["ds"] if o["alt"] == var else 2 - o["ds"]}
            else:
                calls[rs] = {"source": "missing", "count": None}
    for rs, c in calls.items():
        print(f"   {info[rs]['name']:24} {rs:12} {c['source']:9} variant copies {c.get('count')}"
              + (f" (GP {c['gp_max']:.3f}, DR2 {c['dr2']:.2f})" if c["source"] == "imputed" else ""))
    if check:
        ok = sum(x["truth"] == x["imputed"] for x in check)
        print(f"blind check on measured variants: {ok}/{len(check)} correct; " + ", ".join(f"{x['rsid']} {x['truth']}→{x['imputed']} (GP {x['gp_max']:.2f})" for x in check))
    ph = phenotypes(calls)
    print("phenotypes:", ph)
    Path(args.out).write_text(json.dumps({"calls": calls, "blind_check": check, "phenotypes": ph}, indent=1))


if __name__ == "__main__":
    main()
