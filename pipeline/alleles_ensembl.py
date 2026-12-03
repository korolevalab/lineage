"""REF/ALT on GRCh37 for chip SNPs missing from the AADR lists, from Ensembl (cached).

    python3 -I pipeline/alleles_ensembl.py --target data/raw/MyHeritage_raw_dna_data.csv \
        --out data/ref/imputation/alleles_ensembl.json

Only rsIDs are sent; the first allele of Ensembl's allele_string is the reference allele.
A record is kept when Ensembl maps the SNP to the same GRCh37 chromosome and position as
the file.
"""

import argparse
import csv
import json
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

AADR = ["data/ref/aadr/v66.p1_2M.aadr.patch.PUB.snp", "data/ref/aadr/v66.p1_1240K.aadr.patch.PUB.snp",
        "data/ref/aadr/v66.p1_HO.aadr.patch.PUB.snp"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    known = set()
    for fn in AADR:
        for line in open(fn):
            _r, c, _g, p, _a1, _a2 = line.split()
            if c.isdigit():
                known.add((int(c), int(p)))
    todo = {}
    with open(args.target) as f:
        for rec in csv.DictReader(line for line in f if not line.startswith("#")):
            if rec["CHROMOSOME"].isdigit() and rec["RESULT"] not in ("--", ""):
                key = (int(rec["CHROMOSOME"]), int(rec["POSITION"]))
                if key not in known:
                    todo[rec["RSID"]] = key
    out = Path(args.out)
    cache = json.loads(out.read_text()) if out.exists() else {}
    ids = [rs for rs in todo if rs not in cache]
    print(f"SNPs without AADR alleles: {len(todo)}; to fetch: {len(ids)}", flush=True)

    def fetch(chunk):
        req = urllib.request.Request("https://grch37.rest.ensembl.org/variation/homo_sapiens", data=json.dumps({"ids": chunk}).encode(),
                                     headers={"Content-Type": "application/json", "Accept": "application/json"})
        for attempt in range(6):
            try:
                return chunk, json.load(urllib.request.urlopen(req, timeout=300))
            except Exception:  # noqa: BLE001 - retry rate limits and timeouts
                time.sleep(5 * (attempt + 1))
        return chunk, None

    chunks = [ids[k:k + 200] for k in range(0, len(ids), 200)]
    done = 0
    with ThreadPoolExecutor(6) as ex:
        for chunk, data in ex.map(fetch, chunks):
            done += 1
            if data is None:
                continue
            for rs in chunk:
                d = data.get(rs)
                if not d:
                    cache[rs] = None
                    continue
                m = next((m for m in d.get("mappings", []) if m.get("assembly_name") == "GRCh37"
                          and m.get("seq_region_name") == str(todo[rs][0]) and m.get("start") == todo[rs][1]), None)
                cache[rs] = [todo[rs][0], todo[rs][1], m["allele_string"]] if m else None
            if done % 50 == 0 or done == len(chunks):
                out.write_text(json.dumps(cache))
                print(f"   {done}/{len(chunks)} batches", flush=True)
    out.write_text(json.dumps(cache))
    ok = sum(1 for v in cache.values() if v)
    print(f"alleles found for {ok} of {len(cache)} SNPs")


if __name__ == "__main__":
    main()
