# -*- coding: utf-8 -*-
"""Pre-extract Timmers lifegen rows needed by script 41 (avoid 2x full decompression in R).

(a) IV rows: all rows whose chr:pos is in results/iv_key2rsid.csv key37 set
    -> results/coloc_tmp/timmers_iv_rows.tsv (rsid,chr,pos,a1,a0,n,freq1,beta1,se,p)
(b) SELENOT cis window chr3:149000000-152200000 stats
    -> results/coloc_tmp/timmers_window_stats.csv (summary only)
"""
import csv, gzip, os, sys

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REF = os.path.join(BASE, "data", "ref")
RES = os.path.join(BASE, "results")
TMP = os.path.join(RES, "coloc_tmp")
SRC = os.path.join(REF, "lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz")

KEYS_CSV = os.path.join(RES, "iv_key2rsid.csv")
OUT_IV = os.path.join(TMP, "timmers_iv_rows.tsv")
OUT_WIN = os.path.join(TMP, "timmers_window_stats.csv")

def main():
    keys = set()
    with open(KEYS_CSV, encoding="utf-8") as fh:
        rd = csv.DictReader(fh)
        for r in rd:
            keys.add(r["key"])
    print("IV keys:", len(keys))

    n_in = n_iv = n_win = 0
    min_p = float("inf"); n_lt5e8 = 0
    cols_iv = ["rsid", "chr", "pos", "a1", "a0", "n", "freq1", "beta1", "se", "p"]
    with gzip.open(SRC, "rt", encoding="utf-8") as fh, \
         open(OUT_IV, "w", encoding="utf-8", newline="") as fo:
        rd = csv.reader(fh, delimiter="\t")
        hdr = next(rd)
        idx = {c: i for i, c in enumerate(hdr)}
        need = ["rsid", "chr", "pos", "a1", "a0", "n", "freq1", "beta1", "se", "p"]
        miss = [c for c in need if c not in idx]
        if miss:
            print("missing columns:", miss, "header:", hdr[:20]); sys.exit(1)
        w = csv.writer(fo, delimiter="\t")
        w.writerow(need)
        for row in rd:
            n_in += 1
            try:
                chr_ = int(row[idx["chr"]]); pos = int(row[idx["pos"]])
            except (ValueError, IndexError):
                continue
            if chr_ == 3 and 149000000 <= pos <= 152200000:
                n_win += 1
                try:
                    p = float(row[idx["p"]])
                except ValueError:
                    p = 1.0
                if p < min_p: min_p = p
                if p < 5e-8: n_lt5e8 += 1
            if f"{chr_}:{pos}" in keys:
                w.writerow([row[idx[c]] for c in need])
                n_iv += 1
            if n_in % 5000000 == 0:
                print(f"  scanned {n_in} rows...", flush=True)
    print(f"scanned {n_in}; IV rows written: {n_iv}; window rows: {n_win}; min_p: {min_p:.3e}; n<5e-8: {n_lt5e8}")
    with open(OUT_WIN, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["outcome", "n_in_window", "min_p", "n_lt5e8"])
        w.writerow(["Timmers_combined_survival", n_win, f"{min_p:.4g}", n_lt5e8])
    print("DONE")

if __name__ == "__main__":
    main()
