"""Readers for the Allen Ancient DNA Resource (AADR) files.

The genotype file uses the transposed packed EIGENSTRAT format ("TGENO"): a 48-byte
text header "TGENO nind nsnp ihash shash", then one record per individual of
ceil(nsnp / 4) bytes, four SNPs per byte, first SNP in the two high bits. A value
is the number of copies of the first allele in the .snp file; 3 means missing.
"""

import csv
import re
from dataclasses import dataclass

import numpy as np

HEADER_BYTES = 48


@dataclass
class Snps:
    rsid: np.ndarray
    chrom: np.ndarray
    pos: np.ndarray
    a1: np.ndarray
    a2: np.ndarray


def read_snp(path):
    rsid, chrom, pos, a1, a2 = [], [], [], [], []
    with open(path) as f:
        for line in f:
            r, c, _gp, p, x, y = line.split()
            rsid.append(r)
            chrom.append(int(c) if c.isdigit() else {"X": 23, "Y": 24, "MT": 90, "XY": 91}.get(c, 99))
            pos.append(int(p))
            a1.append(x)
            a2.append(y)
    return Snps(np.array(rsid), np.array(chrom, np.int16), np.array(pos, np.int64), np.array(a1), np.array(a2))


def read_ind(path):
    rows = []
    with open(path) as f:
        for line in f:
            gid, sex, grp = line.split()
            rows.append((gid, sex, grp))
    return rows


ANNO_COLUMNS = {
    "genetic_id": 0, "individual_id": 2, "date_bp": 10, "group": 14, "locality": 15,
    "country": 16, "lat": 17, "lon": 18, "molecular_sex": 30, "assessment": 47,
}


def read_anno(path):
    with open(path, encoding="utf-8") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    return [{k: r[i] for k, i in ANNO_COLUMNS.items()} for r in rows[1:]]


class TGeno:
    """Random access to individuals of a TGENO file."""

    def __init__(self, path):
        self.path = path
        with open(path, "rb") as f:
            header = f.read(HEADER_BYTES).split(b"\0")[0].decode()
        m = re.match(r"TGENO\s+(\d+)\s+(\d+)", header)
        if not m:
            raise ValueError(f"not a TGENO file: {header!r}")
        self.nind, self.nsnp = int(m[1]), int(m[2])
        self.rlen = max(48, (self.nsnp + 3) // 4)
        self.map = np.memmap(path, np.uint8, "r", offset=HEADER_BYTES, shape=(self.nind, self.rlen))

    def individual(self, i, snp_idx=None):
        """Allele-1 counts (int8, -1 = missing) for individual i, optionally at snp_idx."""
        row = np.asarray(self.map[i])
        g = np.empty(self.rlen * 4, np.int8)
        g[0::4] = (row >> 6) & 3
        g[1::4] = (row >> 4) & 3
        g[2::4] = (row >> 2) & 3
        g[3::4] = row & 3
        g = g[: self.nsnp]
        if snp_idx is not None:
            g = g[snp_idx]
        g[g == 3] = -1
        return g

    def matrix(self, individuals, snp_idx):
        out = np.empty((len(individuals), len(snp_idx)), np.int8)
        for k, i in enumerate(individuals):
            out[k] = self.individual(i, snp_idx)
        return out
