"""A synthetic demo genome for trying Lineage: no real person is behind it.

    python3 -I pipeline/demo_genome.py --model app/model --out examples/demo-genome.csv.gz

The file has the columns of a MyHeritage raw data file and covers every SNP the app reads.
Genotypes are drawn from public reference allele frequencies, never from a real file:

- ancestry SNPs of the model: a mosaic of two copies whose pieces come from East Europeans
  (Lithuanians, Belarusians, Ukrainians) or Nganasans, mixed ALPHA : 1 - ALPHA, T generations
  ago, with the frequencies the painting model uses (the same pulse model as the painting
  check in pipeline/painting.py);
- trait, score and medicine SNPs: 1000 Genomes European frequencies from Ensembl;
- Neanderthal sites: the average European rate of Neanderthal-derived alleles.

Alleles come from the AADR SNP lists and the Ensembl caches, not from a genotype file.
"""

import argparse
import gzip
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from analyze import load  # noqa: E402

ALPHA, T = 0.15, 30          # Nganasan share and generations since the mixture
NEA_RATE = 0.11              # Neanderthal-derived alleles per copy at the sites, the European median
NEA_KNOWN = {"rs17078348": 0.07, "rs2660": 0.37}   # European frequency of the Neanderthal tag allele
AADR = ["data/ref/aadr/v66.p1_HO.aadr.patch.PUB.snp", "data/ref/aadr/v66.p1_1240K.aadr.patch.PUB.snp",
        "data/ref/aadr/v66.p1_2M.aadr.patch.PUB.snp"]
# GRCh37 reference alleles of medicine SNPs that are on neither AADR list nor the chip (Ensembl)
PGX_REF = {"rs9923231": "C", "rs3918290": "C", "rs55886062": "A", "rs75017182": "G"}
RNG = np.random.default_rng(2026)


def aadr_snps():
    """{(chrom, pos): (rsid, a1, a2)} from the public AADR lists."""
    out = {}
    for fn in AADR:
        for line in open(fn):
            rs, c, _g, p, a1, a2 = line.split()
            if c.isdigit():
                out.setdefault((int(c), int(p)), (rs, a1, a2))
    return out


def mosaic(chrom, gpos):
    """Ancestry of each copy along the genome: True for a Nganasan piece."""
    anc = np.zeros((2, len(chrom)), bool)
    for copy in range(2):
        for c in np.unique(chrom):
            idx = np.flatnonzero(chrom == c)
            pos, end, state = gpos[idx[0]], gpos[idx[-1]], RNG.random() < ALPHA
            while pos <= end:
                nxt = pos + RNG.exponential(1 / T)
                anc[copy, idx[(gpos[idx] >= pos) & (gpos[idx] < nxt)]] = state
                pos, state = nxt, RNG.random() < ALPHA
    return anc


def pair(p_effect, effect, other):
    """A genotype with each copy carrying the effect allele with probability p_effect."""
    return "".join(effect if RNG.random() < p_effect else other for _ in range(2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default="app/model")
    ap.add_argument("--out", default="examples/demo-genome.csv.gz")
    args = ap.parse_args()
    meta, arr = load(args.model)
    model = Path(args.model)
    known = aadr_snps()
    rows = {}

    chrom, pos = arr["snp_chrom"].astype(int), arr["snp_pos"].astype(int)
    pA = (arr["paint_pA"].astype(float) + 0.5) / 65536
    pB = (arr["paint_pB"].astype(float) + 0.5) / 65536
    anc = mosaic(chrom, arr["snp_gpos"])
    for j in range(meta["n_snps"]):
        a1, a2 = "ACGT"[arr["snp_a1"][j]], "ACGT"[arr["snp_a2"][j]]
        g = "".join(a1 if RNG.random() < (pB[j] if anc[k, j] else pA[j]) else a2 for k in range(2))
        rs = known.get((chrom[j], pos[j]), (f"i{chrom[j]}_{pos[j]}",))[0]
        rows[(chrom[j], pos[j])] = (rs, g)

    def add(rs, c, p, g):
        rows.setdefault((c, p), (rs, g))

    ens = json.loads(Path("data/ref/traits/ensembl.json").read_text())
    for t in json.loads((model / "traits.json").read_text()):
        for s in t["snps"]:
            e = ens[s["rsid"]]
            f = e["freqs"]["CEU"]
            other = max((a for a in f if a != s["allele"]), key=f.get,
                        default=next(a for a in e["allele_string"].split("/") if a != s["allele"]))
            add(s["rsid"], *s["pos37"], pair(f.get(s["allele"], 0.0), s["allele"], other))

    ensembl_alleles = json.loads(Path("data/ref/imputation/alleles_ensembl.json").read_text())

    def other_allele(rs, c, p, allele, fallback=""):
        """The second allele of a SNP: AADR first, then Ensembl GRCh37 (reference allele first)."""
        if (c, p) in known:
            a1, a2 = known[(c, p)][1:]
            if allele in (a1, a2):
                return a2 if allele == a1 else a1
        if rs in PGX_REF:
            return PGX_REF[rs]
        v = ensembl_alleles.get(rs)
        alts = [a for a in (v[2].split("/") if v else fallback) if a != allele and a in "ACGT"]
        return alts[0] if alts else None

    for t in json.loads((model / "scores.json").read_text())["traits"]:
        for rs, c, p, a, _w, fe, _ff, alleles in t["snps"]:
            other = other_allele(rs, c, p, a, alleles)
            if other:
                add(rs, c, p, pair(fe, a, other))

    for g in json.loads((model / "pgx.json").read_text())["genes"]:
        for rs, allele, _label, c, p, freq in g["variants"]:
            other = other_allele(rs, c, p, allele)
            if other:
                add(rs, c, p, pair(freq, allele, other))

    nea = json.loads((model / "neanderthal.json").read_text())
    for c, p, a, other in nea["sites"]:
        add(known.get((c, p), (f"i{c}_{p}",))[0], c, p, pair(NEA_RATE, a, other))
    for c, p, a, other in nea["control"]:
        add(known.get((c, p), (f"i{c}_{p}",))[0], c, p, other * 2)
    for k in nea["known"]:
        add(k["rsid"], k["chrom"], k["pos"], pair(NEA_KNOWN[k["rsid"]], k["allele"],
                                                   other_allele(k["rsid"], k["chrom"], k["pos"], k["allele"])))

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(out, "wt") as f:
        f.write("# Synthetic demo genome for Lineage, in the MyHeritage raw data format. Not a real person.\n")
        f.write(f"# Drawn from reference allele frequencies by pipeline/demo_genome.py: East European and Nganasan pieces\n"
                f"# mixed {1 - ALPHA:.0%} : {ALPHA:.0%} about {T} generations ago. Reference: GRCh37, forward strand.\n")
        f.write("RSID,CHROMOSOME,POSITION,RESULT\n")
        for (c, p), (rs, g) in sorted(rows.items()):
            f.write(f'"{rs}","{c}","{p}","{g}"\n')
    print(f"{len(rows)} SNPs, Nganasan share of the copies {anc.mean():.3f}; written to {out}")


if __name__ == "__main__":
    main()
