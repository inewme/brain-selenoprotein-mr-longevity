# -*- coding: utf-8 -*-
"""liftOver eQTL Catalogue fetched CSVs: GRCh38 -> GRCh37 (hg38ToHg19 chain).
Proper CSV parsing (quoted fields w/ embedded newlines handled), strip whitespace.
"""
import csv
import glob
import os

from liftover import ChainFile

BASE = r"D:\code\bioinformatics\life\sl"
SRC_DIR = os.path.join(BASE, "results", "coloc_tmp", "eqtlcat")
CHAIN = os.path.join(BASE, "data", "ref", "hg38ToHg19.over.chain")

ch = ChainFile(CHAIN)

files = sorted(glob.glob(os.path.join(SRC_DIR, "QTD*_ENSG*.csv")))
files = [f for f in files if not f.endswith("_b37.csv")]
print("files:", len(files), flush=True)

tot_in = tot_out = tot_drop = 0
for f in files:
    out = f[:-4] + "_b37.csv"
    n_in = n_ok = 0
    with open(f, "r", encoding="utf-8", newline="") as fh, \
         open(out, "w", encoding="utf-8", newline="") as of:
        rd = csv.reader(fh)
        w = csv.writer(of)
        hdr = next(rd)
        w.writerow(hdr)
        for r in rd:
            if len(r) < 11:
                continue
            n_in += 1
            chrom = r[0].strip()
            try:
                pos = int(r[1])
            except ValueError:
                continue
            try:
                hit = ch["chr" + chrom][pos]
            except (KeyError, ValueError):
                hit = []
            if not hit:
                tot_drop += 1
                continue
            r[1] = str(hit[0][1])  # chain 输出 start 即 1-based pos（已对照 rtracklayer 验证）
            if len(r) >= 11:
                r[10] = (r[10] or "").strip()  # rsid: strip stray newline/quotes
            w.writerow(r)
            n_ok += 1
    tot_in += n_in; tot_out += n_ok
    print(f"{os.path.basename(f)}: {n_ok}/{n_in}", flush=True)

print(f"TOTAL in={tot_in} out={tot_out} drop={tot_drop}")
