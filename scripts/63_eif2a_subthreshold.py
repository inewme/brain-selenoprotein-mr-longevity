# -*- coding: utf-8 -*-
"""63_eif2a_subthreshold.py — M4②: rs113159855 对邻基因 EIF2A 的亚阈值 eQTL 检查。

方法: eQTL Catalogue r7 远程 tabix 区域查询 (17 个脑数据集, GRCh38 坐标),
查 rs113159855 (GRCh38 pos) 处所有行, 过滤 molecular_trait_id/gene_id = EIF2A。
同时报告该 rsid 对所有 trait 的最强信号 (排除 SELENOT)。
输出: results/eif2a_rs113159855_subthreshold.csv
"""
import csv, gzip, io, os, sys, re

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eqtlcat_fetch import region_query

BASE = r"D:\code\bioinformatics\life\sl"
EQTL_DIR = os.path.join(BASE, "results", "coloc_tmp", "eqtlcat")
GTFS = os.path.join(BASE, "data", "ref", "gencode.v44.annotation.gtf.gz")
OUT = os.path.join(BASE, "results", "eif2a_rs113159855_subthreshold.csv")

RSID = "rs113159855"

# 1. GRCh38 位置: 从原始 (未 lift) SELENOT csv 中取
pos38 = None
for f in sorted(os.listdir(EQTL_DIR)):
    if re.match(r"QTD\d+_ENSG00000198843\.csv$", f):
        with io.open(os.path.join(EQTL_DIR, f), encoding="utf-8") as fh:
            for ln in fh:
                if RSID in ln:
                    parts = ln.split(",")
                    pos38 = int(parts[1])
                    break
        if pos38:
            break
assert pos38, "rs113159855 GRCh38 position not found"
print("rs113159855 GRCh38 pos:", pos38, flush=True)

# 2. EIF2A ENSG (GENCODE v44)
eif2a_ensg = None
with gzip.open(GTFS, "rt") as fh:
    for ln in fh:
        if 'gene_name "EIF2A"' in ln and ln.startswith("chr3"):
            m = re.search(r'gene_id "([^"]+)"', ln)
            eif2a_ensg = m.group(1).split(".")[0]
            break
print("EIF2A ENSG:", eif2a_ensg, flush=True)

# 3. 17 个脑数据集 (与 40_selenot_brain_coloc.R 同集合)
qtds = sorted({f.split("_")[0] for f in os.listdir(EQTL_DIR)
               if re.match(r"QTD\d+_ENSG00000198843_b37\.csv$", f)})
print("datasets:", len(qtds), qtds, flush=True)

# dataset -> tissue (从 b37 csv 的 tissue 列取)
tissue_map = {}
for q in qtds:
    f = os.path.join(EQTL_DIR, f"{q}_ENSG00000198843_b37.csv")
    with io.open(f, encoding="utf-8") as fh:
        rd = csv.reader(fh)
        hdr = next(rd)
        ti = hdr.index("tissue")
        for row in rd:
            tissue_map[q] = row[ti]
            break
print("tissues:", tissue_map, flush=True)

rows_out = []
# eQTL Catalogue r7 all.tsv.gz 列序 (与 39_fetch_selenot_eqtl.py 一致):
# 0=molecular_trait_id, 1=chr, 2=pos, 3=ref, 4=alt, 6=ma_samples, 7=maf,
# 8=pvalue, 9=beta, 10=se, 13=an, 18=rsid
for q in qtds:
    try:
        hdr, rows = region_query(q, "3", pos38 - 500, pos38 + 500)
    except Exception as exc:
        print(f"{q}: ERROR {exc}", flush=True)
        continue
    best = {}   # (trait) -> best (min p) row
    n_total = 0
    for r in rows:
        if len(r) < 19 or not r[13]:
            continue
        try:
            pos = int(r[2])
        except ValueError:
            continue
        if abs(pos - pos38) > 500:
            continue
        rsid = (r[18] or "").strip()
        if rsid != RSID:
            continue
        n_total += 1
        trait = r[0]
        try:
            p = float(r[8]); b = float(r[9])
        except ValueError:
            continue
        if trait not in best or p < best[trait][0]:
            best[trait] = (p, b)
    print(f"{q} ({tissue_map.get(q)}): rows@pos {n_total}, traits {len(best)}", flush=True)
    for trait, (p, b) in sorted(best.items(), key=lambda kv: kv[1][0]):
        rows_out.append({
            "dataset": q, "tissue": tissue_map.get(q, ""), "rsid": RSID,
            "molecular_trait_id": trait,
            "is_eif2a": int(eif2a_ensg in trait),
            "is_selenot": int("ENSG00000198843" in trait),
            "beta": b, "pvalue": p,
        })

with io.open(OUT, "w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows_out[0].keys()))
    w.writeheader()
    w.writerows(rows_out)
print("saved:", OUT, len(rows_out), "rows", flush=True)
