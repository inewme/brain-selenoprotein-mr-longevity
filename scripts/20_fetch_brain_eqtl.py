# -*- coding: utf-8 -*-
"""Phase 3 direction 1: fetch full cis region stats for 3 strong genes
from 17 brain datasets (eQTL Catalogue r7, ge method, tabix region queries).

Output: results/coloc_tmp/eqtlcat/<QTD>_<gene>.csv (one row per variant-gene pair)
"""
import os
import sys
import csv
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eqtlcat_fetch import region_query, qtd_to_qts

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "coloc_tmp", "eqtlcat")
os.makedirs(OUT_DIR, exist_ok=True)
META = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "ref", "eqtlcat_dataset_metadata_r7.tsv")

GENES = [
    ("KALRN", "ENSG00000160145", "3", 124119453),
    ("NDUFA9", "ENSG00000139180", "12", 4756282),
    ("SNTA1", "ENSG00000101400", "20", 32013729),
]
WINDOW = 1_000_000

DATASETS = [
    ("QTD000146", "GTEx_amygdala"), ("QTD000151", "GTEx_ACC"),
    ("QTD000156", "GTEx_caudate"), ("QTD000161", "GTEx_cerebellar_hemisphere"),
    ("QTD000166", "GTEx_cerebellum"), ("QTD000171", "GTEx_cortex"),
    ("QTD000176", "GTEx_frontal_cortex_BA9"), ("QTD000181", "GTEx_hippocampus"),
    ("QTD000186", "GTEx_hypothalamus"), ("QTD000191", "GTEx_nucleus_accumbens"),
    ("QTD000196", "GTEx_putamen"), ("QTD000201", "GTEx_spinal_cord"),
    ("QTD000206", "GTEx_substantia_nigra"),
    ("QTD000075", "CommonMind_DLPFC"), ("QTD000051", "BrainSeq_DLPFC"),
    ("QTD000041", "Braineac2_putamen"), ("QTD000046", "Braineac2_SN"),
]


def sample_size(qtd):
    with open(META, "r", encoding="utf-8-sig") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        di, si = header.index("dataset_id"), header.index("sample_size")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[di] == qtd:
                return int(f[si])
    return None


def main():
    # metadata: qtd -> sample_size
    n_map = {qtd: sample_size(qtd) for qtd, _ in DATASETS}
    log = open(os.path.join(OUT_DIR, "fetch_log.txt"), "w", encoding="utf-8")
    for qtd, label in DATASETS:
        qts = qtd_to_qts(qtd)
        for gsym, gene, chrom, tss in GENES:
            out_csv = os.path.join(OUT_DIR, f"{qtd}_{gene}.csv")
            if os.path.exists(out_csv) and os.path.getsize(out_csv) > 100:
                log.write(f"SKIP {qtd} {gsym} (exists)\n"); log.flush()
                continue
            t0 = time.time()
            try:
                hdr, rows = region_query(qtd, chrom, tss - WINDOW, tss + WINDOW, gene_filter=gene)
            except Exception as e:
                log.write(f"FAIL {qtd} {gsym}: {type(e).__name__} {str(e)[:150]}\n"); log.flush()
                time.sleep(3)
                continue
            with open(out_csv, "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh)
                w.writerow(["chr", "pos", "ref", "alt", "beta", "se", "pvalue", "maf",
                            "ma_samples", "an", "rsid", "dataset", "tissue", "N"])
                for r in rows:
                    if len(r) < 19 or not r[13]:
                        continue
                    an = int(float(r[13]))
                    w.writerow([r[1], r[2], r[3], r[4], r[9], r[10], r[8], r[7],
                                r[6], an, r[18], qtd, label, n_map[qtd]])
            log.write(f"OK {qtd} {label} {gsym}: {len(rows)} rows ({time.time()-t0:.0f}s)\n")
            log.flush()
            time.sleep(2)  # EBI anti-DoS: pace requests
    log.write("ALL DONE\n")
    log.close()
    print("ALL DONE")


if __name__ == "__main__":
    main()
