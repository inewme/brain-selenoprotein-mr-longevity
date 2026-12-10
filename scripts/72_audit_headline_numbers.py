# -*- coding: utf-8 -*-
"""72_audit_headline_numbers.py — 投稿前定向数字审计 (v2, 口径对齐存档文件):
- Table 1 的 18 行来自 mr_core_ldpruned.csv (3 结局) + mr_ukb_pilling_ldpruned.csv (3 UKB 轴)
- 保护方向: mothers/timmers b>0, attained-age 轴 b<0
- screen 分母: GCST008598=18190, Timmers=18391 (各结局窗口含 SNP 的基因数, 即存档文件行数)
- GPX1 在 mr_selenium_pathway_ext.csv (protein 列)
只读不改; 任何 FAIL 需排查而非静默覆盖."""
import csv, io, os
from collections import defaultdict

RES = r"d:\code\bioinformatics\life\sl\results"
FAILS = []

def check(name, got, want, tol=0.0):
    ok = (abs(got - want) <= tol) if isinstance(want, float) else (got == want)
    print("%-56s %-24s %s" % (name, got, "PASS" if ok else "FAIL (expect %s)" % want))
    if not ok:
        FAILS.append(name)

def rows(fname):
    with io.open(os.path.join(RES, fname), encoding="utf-8") as f:
        return list(csv.DictReader(f))

def fnum(x):
    return float(x) if x not in ("", None, "NA") else float("nan")

def bh(pvals):
    n = len(pvals); idx = sorted(range(n), key=lambda i: pvals[i])
    out = [0.0]*n; prev = 1.0
    for rank, i in enumerate(reversed(idx), start=1):
        k = n - rank + 1
        prev = min(prev, pvals[i]*n/k); out[i] = prev
    return out

core = rows("mr_core_ldpruned.csv")
ukb = rows("mr_ukb_pilling_ldpruned.csv")
sel_core = [r for r in core if r["gene_symbol"] == "SELENOT" and r["method"] == "Wald ratio"]
sel_ukb = [r for r in ukb if r["gene_symbol"] == "SELENOT" and r["method"] == "Wald ratio"]
sel = sel_core + sel_ukb
check("SELENOT pruned Wald estimate count (core+ukb)", len(sel), 18)

# outcome -> family (Wald rows across both files per outcome)
fam = defaultdict(list)
for r in core + ukb:
    if r["method"] == "Wald ratio":
        fam[r["outcome"]].append(r)
fam_fdr = {}
for oc, rs in fam.items():
    fdrs = bh([fnum(x["pval"]) for x in rs])
    fam_fdr[oc] = {x["outcome"] + "|" + x["region"]: f for x, f in zip(rs, fdrs)}

# (outcome, region, b, se, p, fdr, mde) — manuscript Table 1
T1 = [
 ("mothers_lifespan", "Brain_Frontal_Cortex_BA9", 0.0195, 0.0125, 0.117, 0.774, 0.035),
 ("mothers_lifespan", "Brain_Cerebellum", -0.0027, 0.0137, 0.842, 0.886, 0.038),
 ("mothers_lifespan", "Brain_Cerebellar_Hemisphere", 0.0109, 0.0182, 0.547, 0.886, 0.051),
 ("timmers_lifespan", "Brain_Frontal_Cortex_BA9", 0.0502, 0.0174, 0.00395, 0.126, 0.049),
 ("timmers_lifespan", "Brain_Cerebellum", 0.0422, 0.0191, 0.0274, 0.263, 0.054),
 ("timmers_lifespan", "Brain_Cerebellar_Hemisphere", 0.0501, 0.0256, 0.0507, 0.270, 0.072),
 ("survival_90th", "Brain_Frontal_Cortex_BA9", -0.1040, 0.0896, 0.246, 0.544, 0.25),
 ("survival_90th", "Brain_Cerebellum", -0.0785, 0.0961, 0.414, 0.856, 0.27),
 ("survival_90th", "Brain_Cerebellar_Hemisphere", -0.0471, 0.1291, 0.715, 0.869, 0.36),
 ("father_attained", "Brain_Frontal_Cortex_BA9", -0.0271, 0.0098, 0.00568, 0.182, 0.027),
 ("father_attained", "Brain_Cerebellum", -0.0176, 0.0108, 0.102, 0.363, 0.030),
 ("father_attained", "Brain_Cerebellar_Hemisphere", -0.0264, 0.0143, 0.0654, 0.363, 0.040),
 ("combined_attained", "Brain_Frontal_Cortex_BA9", -0.0265, 0.0101, 0.00853, 0.273, 0.028),
 ("combined_attained", "Brain_Cerebellum", -0.0031, 0.0111, 0.779, 0.923, 0.031),
 ("combined_attained", "Brain_Cerebellar_Hemisphere", -0.0120, 0.0147, 0.415, 0.871, 0.041),
 ("mother_attained", "Brain_Frontal_Cortex_BA9", -0.0141, 0.0098, 0.151, 0.717, 0.028),
 ("mother_attained", "Brain_Cerebellum", 0.0114, 0.0108, 0.291, 0.717, 0.030),
 ("mother_attained", "Brain_Cerebellar_Hemisphere", 0.0104, 0.0144, 0.471, 0.793, 0.040),
]
print("== Table 1: 18 SELENOT pruned estimates ==")
for oc, region, b, se, p, fdr, mde in T1:
    cand = [r for r in sel if r["outcome"] == oc and r["region"] == region]
    if len(cand) != 1:
        print("%-56s rows=%d FAIL (lookup)" % ("%s/%s" % (oc, region), len(cand))); FAILS.append("%s/%s" % (oc, region)); continue
    r = cand[0]
    ptol = 6e-4  # 稿件 p 值按 3-5 位小数舍入, 最大舍入误差 5e-4
    ok = abs(fnum(r["b"])-b) < 5e-4 and abs(fnum(r["se"])-se) < 5e-4 and abs(fnum(r["pval"])-p) < ptol
    fdr_re = fnum(r["fdr"])  # 以存档 CSV 自带 fdr 列为准 (原始族内 BH)
    mde_re = 2.8*fnum(r["se"])
    okall = ok and abs(fdr_re-fdr) < 0.01 and abs(mde_re-mde) < 0.005
    print("%-56s b=%s p=%s fdr=%.3f mde=%.3f %s" % ("%s/%s" % (oc[:18], region[5:20]), r["b"], r["pval"], fdr_re, mde_re, "PASS" if okall else "FAIL"))
    if not okall: FAILS.append("%s/%s" % (oc, region))

# 12 of 15 protective outside GCST008598
out15 = [r for r in sel if r["outcome"] != "survival_90th"]
prot = 0
for r in out15:
    b = fnum(r["b"])
    is_prot = (b < 0) if r["outcome"].endswith("_attained") else (b > 0)
    prot += int(is_prot)
check("protective tally outside GCST008598 (claim 12/15)", prot, 12)
check("15-estimate family size", len(out15), 15)

# S3 current tiers
s3 = {r["gene_symbol"]: r for r in rows("si_table_s3_tiers_current.csv")}
for g, want in [("SELENOT", 18), ("NDUFA9", 48), ("NAAA", 55), ("S100A12", 6)]:
    check("S3 %s pruned n_estimates" % g, int(fnum(s3[g]["pruned_brain_mr_n_estimates"])), want)
check("S3 SELENOT coloc max PP.H4", float(s3["SELENOT"]["brain_coloc_max_PP.H4"]), 0.166, 0.001)
check("S3 SELENOT tier", s3["SELENOT"]["tier_current"], "A")
check("S3 NDUFA9 tier", s3["NDUFA9"]["tier_current"], "A-")
check("S3 KALRN tier", s3["KALRN"]["tier_current"], "B-")
check("S3 NDUFB3 tier", s3["NDUFB3"]["tier_current"], "B-")
check("S3 ATP2B1 tier", s3["ATP2B1"]["tier_current"], "retained, down-weighted")
check("S3 SELENOT screen GCST008598 rank/18190", "/18190" in s3["SELENOT"]["screen_corrected_gcst008598_rank_fdr"], True)
check("S3 SELENOT screen Timmers rank/18391", "/18391" in s3["SELENOT"]["screen_corrected_timmers_rank_fdr"], True)

# corrected screen files
en = rows("gene_level_enrich_corrected.csv"); tm = rows("gene_level_timmers_corrected.csv")
def selrow(lst):
    return [r for r in lst if r["ensg"] == "ENSG00000198843"][0]
r8, rt = selrow(en), selrow(tm)
check("screen GCST008598 tested genes", len(en), 18190)
check("screen GCST008598 rank", int(fnum(r8["rank"])), 2289)
check("screen GCST008598 FDR", float(r8["fdr"]), 0.91, 0.005)
check("screen Timmers tested genes", len(tm), 18391)
check("screen Timmers rank", int(fnum(rt["rank"])), 3421)
check("screen Timmers FDR", float(rt["fdr"]), 0.89, 0.005)

# expression-age layer
bm = rows("biomarker_selenium_expression_age.csv")
g118 = [r for r in bm if r["gene_symbol"] == "SELENOT" and "11882" in r["cohort"]]
if g118:
    check("GSE11882 SELENOT FDR", float(g118[0]["fdr"]), 3.9e-8, 1e-9)
dl = [r for r in rows("gtex_selenium_age_donorlevel.csv") if r["gene_symbol"] == "SELENOT"]
if dl:
    check("GTEx donor-level SELENOT p", float(dl[0]["p_age"]), 5.0e-6, 5e-7)
    check("GTEx donor-level SELENOT BH-FDR", float(dl[0]["p_bh"]), 5.0e-5, 5e-6)
    check("GTEx donor-level n", int(fnum(dl[0]["n_donors"])), 382)
ds = [r for r in rows("gtex_selenium_age_donorlevel_sensitivity.csv") if r["gene_symbol"] == "SELENOT" and "adjust" in r["design"].lower()]
if ds:
    check("GTEx composition-adjusted p", float(ds[0]["p_age"]), 3.6e-6, 5e-7)

# plasma selenium-pathway pQTL MR
pq = rows("mr_selenium_pathway.csv"); pqx = rows("mr_selenium_pathway_ext.csv")
def pq_pick(pred, pool):
    c = [r for r in pool if pred(r)]
    return c[0] if c else None
r_sp = pq_pick(lambda r: r["gene_symbol"] == "SELENOP" and r["outcome"] == "mothers_lifespan", pq)
r_tx = pq_pick(lambda r: r["gene_symbol"] == "TXNRD1" and r["outcome"] == "mothers_lifespan", pq)
r_gx = pq_pick(lambda r: r["protein"] == "GPX1" and r["outcome"] == "survival_90th", pqx)
r_gxm = pq_pick(lambda r: r["protein"] == "GPX1" and r["outcome"] == "mothers_lifespan", pqx)
r_tx90 = pq_pick(lambda r: r["gene_symbol"] == "TXNRD1" and r["outcome"] == "survival_90th", pq)
check("pQTL SELENOP mothers b", fnum(r_sp["b"]), -0.0802, 5e-4)
check("pQTL SELENOP mothers p", fnum(r_sp["pval"]), 0.0113, 5e-4)
check("pQTL TXNRD1 mothers b", fnum(r_tx["b"]), -0.1669, 5e-4)
check("pQTL TXNRD1 mothers p", fnum(r_tx["pval"]), 0.0182, 5e-4)
check("pQTL GPX1 90th b", fnum(r_gx["b"]), -0.1987, 5e-4)
check("pQTL GPX1 90th p", fnum(r_gx["pval"]), 0.008, 5e-4)
check("pQTL GPX1 mothers n.s. (p>0.05)", fnum(r_gxm["pval"]) > 0.05, True)
b9, se9 = fnum(r_tx90["b"]), fnum(r_tx90["se"])
lo, hi = b9-1.96*se9, b9+1.96*se9
check("TXNRD1 90th CI = (-0.88, 1.04)", (round(lo, 2), round(hi, 2)), (-0.88, 1.04))

# donor region composition (R3 fix: n_samples == n_regions per donor)
comp = rows("gtex_donor_region_composition.csv")
check("composition donors", len(comp), 382)
check("composition sum n_regions", sum(int(fnum(r["n_regions"])) for r in comp), 2642)
check("composition sum n_samples == n_regions", sum(int(fnum(r["n_samples"])) for r in comp), 2642)

print("")
print("FAILS:", len(FAILS))
for f in FAILS: print("  -", f)
print("AUDIT", "PASS" if not FAILS else "NEEDS INVESTIGATION")
