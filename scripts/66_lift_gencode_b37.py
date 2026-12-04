# -*- coding: utf-8 -*-
"""66_lift_gencode_b37.py — screen 修复第一步: eQTLGen epi 19,250 probe 基因的
GRCh37 坐标 (GENCODE v44 GRCh38 gene body lift 到 b37, hg38ToHg19 chain)。
输出: results/gencode_epigene_b37.csv (ensg, chr37, start37, end37, lift_ok)
"""
import csv, gzip, os, io
from liftover import ChainFile

BASE = r"D:\code\bioinformatics\life\sl"
EPI = os.path.join(BASE, "data", "ref", "smr_besd",
                   "cis-eQTLs-full_eQTLGen_AF_incl_nr_formatted_20191212.new.txt_besd-dense.epi")
GTF = os.path.join(BASE, "data", "ref", "gencode.v44.annotation.gtf.gz")
CHAIN = os.path.join(BASE, "data", "ref", "hg38ToHg19.over.chain")
OUT = os.path.join(BASE, "results", "gencode_epigene_b37.csv")

# 1. epi probe 集合
probes = set()
with io.open(EPI, encoding="utf-8") as fh:
    for ln in fh:
        p = ln.rstrip("\n").split("\t")
        probes.add(p[1])
print("epi probes:", len(probes), flush=True)

# 2. GENCODE v44 gene 行
genes = {}
with gzip.open(GTF, "rt") as fh:
    for ln in fh:
        if not ln.startswith("chr") or "\tgene\t" not in ln:
            continue
        f = ln.rstrip("\n").split("\t")
        chrom = f[0][3:] if f[0].startswith("chr") else f[0]
        if chrom in ("X", "Y", "M") or not chrom.isdigit():
            continue
        attr = f[8]
        gid = attr.split('gene_id "')[1].split('"')[0].split(".")[0]
        if gid in probes:
            genes[gid] = (chrom, int(f[3]), int(f[4]))
print("gencode hits:", len(genes), "/", len(probes), flush=True)

# 3. lift GRCh38 -> GRCh37
ch = ChainFile(CHAIN)
rows, n_ok, n_fail = [], 0, 0
for gid, (chrom, s, e) in sorted(genes.items()):
    try:
        h1 = ch["chr" + chrom][s]
        h2 = ch["chr" + chrom][e]
    except Exception:
        h1 = h2 = []
    if h1 and h2 and h1[0][0] == h2[0][0]:
        rows.append([gid, h1[0][0].replace("chr", ""), h1[0][1], h2[0][1]])
        n_ok += 1
    else:
        rows.append([gid, chrom, "", ""])
        n_fail += 1
with io.open(OUT, "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["ensg", "chr37", "start37", "end37"])
    w.writerows(rows)
print(f"saved {OUT}: ok={n_ok} fail={n_fail}", flush=True)
