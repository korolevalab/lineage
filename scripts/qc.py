"""Basic quality check of a MyHeritage raw data file.

Prints aggregate numbers only (no genotypes): SNP counts per chromosome, call rate,
heterozygosity on the autosomes and on X outside the pseudoautosomal regions, and,
when a second file is given, how well the two files agree.

    python3 -I scripts/qc.py data/raw/MyHeritage_raw_dna_data.csv [other.csv]
"""

import csv
import sys
from collections import Counter

# GRCh37 pseudoautosomal regions on X: heterozygous calls there say nothing about sex.
PAR_X = [(60_001, 2_699_520), (154_931_044, 155_260_560)]


def read(path):
    rows = {}
    with open(path, newline="") as f:
        lines = (line for line in f if not line.startswith("#"))
        for rec in csv.DictReader(lines):
            rows[rec["RSID"]] = (rec["CHROMOSOME"], int(rec["POSITION"]), rec["RESULT"])
    return rows


def in_par(pos):
    return any(lo <= pos <= hi for lo, hi in PAR_X)


def summary(rows):
    per_chrom = Counter(c for c, _, _ in rows.values())
    called = {k: v for k, v in rows.items() if v[2] not in ("--", "00", "")}
    alleles = Counter(g for _, _, g in called.values() for g in g)

    def het(selector):
        calls = [g for c, p, g in called.values() if selector(c, p) and len(g) == 2]
        h = sum(g[0] != g[1] for g in calls)
        return h, len(calls)

    auto_h, auto_n = het(lambda c, p: c.isdigit())
    x_h, x_n = het(lambda c, p: c == "X" and not in_par(p))
    y_n = sum(1 for c, _, _ in called.values() if c == "Y")
    mt_n = sum(1 for c, _, _ in called.values() if c == "MT")

    order = [str(i) for i in range(1, 23)] + ["X", "Y", "XY", "MT"]
    print(f"SNPs: {len(rows):,}   called: {len(called):,} ({len(called) / len(rows):.2%})")
    print("per chromosome:", ", ".join(f"{c}:{per_chrom[c]:,}" for c in order if per_chrom[c]))
    print("other chromosome codes:", sorted(set(per_chrom) - set(order)) or "none")
    print("allele letters:", dict(alleles))
    print(f"autosomal heterozygosity: {auto_h / auto_n:.3f} ({auto_n:,} calls)")
    print(f"X heterozygosity outside PAR: {x_h / max(x_n, 1):.3f} ({x_n:,} calls)")
    print(f"Y calls: {y_n:,}   MT calls: {mt_n:,}")


def compare(a, b):
    shared = a.keys() & b.keys()
    both = [k for k in shared if a[k][2] not in ("--", "") and b[k][2] not in ("--", "")]
    same = sum(sorted(a[k][2]) == sorted(b[k][2]) for k in both)
    print(f"shared SNPs: {len(shared):,}   called in both: {len(both):,}")
    print(f"genotype concordance: {same / max(len(both), 1):.4%}")


if __name__ == "__main__":
    first = read(sys.argv[1])
    summary(first)
    if len(sys.argv) > 2:
        print("\n--- comparison with", sys.argv[2].rsplit("/", 1)[-1])
        compare(first, read(sys.argv[2]))
