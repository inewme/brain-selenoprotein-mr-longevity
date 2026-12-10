# -*- coding: utf-8 -*-
"""70_make_s3_current.py — R1(第二轮审稿): 以剪枝主配置+更正 screen+signal-aware coloc
重新生成 SI Table S3 的分级表 (si_table_s3_tiers_current.csv), 与正文 SI S3 概述/
Fig 1/Fig 5 四方一致。旧 evidence_grade.csv 为未剪枝遗留配置 (SELT grade=C 等), 不再入 SI。
分级口径 = 稿件 SI S3 概述段 (唯一权威): SELENOT A / NDUFA9 A− / KALRN·NDUFB3 B− /
ATP2B1 retained down-weighted; 其余候选正文未授字母, 表中如实标注 "not separately letter-graded"。
"""
import csv, os

RES = r"d:\code\bioinformatics\life\sl\results"
OUT = os.path.join(RES, "si_table_s3_tiers_current.csv")

GENES = [  # (current, legacy, ensg, tier, tier_note)
    ("SELENOT", "SELT",    "ENSG00000198843", "A",
     "direction-consistent across all non-colocalization layers; pruned MR nominal-only (min FDR = 0.126)"),
    ("NDUFB3",  "NDUFB3",  "ENSG00000119013", "B-", "pruned MR protective-direction in cerebellum (UKB axes nominal); brain coloc none"),
    ("NDUFA9",  "NDUFA9",  "ENSG00000139180", "A-",
     "blood-benchmark MR significant + brain coloc partial; pruned brain MR direction-mixed (Timmers conflict)"),
    ("KALRN",   "KALRN",   "ENSG00000160145", "B-", "blood-benchmark MR significant; pruned brain MR direction-mixed, none nominal"),
    ("FCGR2A",  "FCGR2A",  "ENSG00000143226", "not separately letter-graded",
     "peripheral (blood-myeloid) candidate; blood MR + coloc partial; no pruned brain instrument"),
    ("SNTA1",   "SNTA1",   "ENSG00000101400", "not separately letter-graded",
     "blood-benchmark MR significant; brain coloc conflict (adverse-direction configuration)"),
    ("S100A8",  "S100A8",  "ENSG00000143546", "not separately letter-graded",
     "peripheral (blood-myeloid) candidate; no pruned brain instrument"),
    ("S100A9",  "S100A9",  "ENSG00000163220", "not separately letter-graded",
     "peripheral (blood-myeloid) candidate; no pruned brain instrument"),
    ("S100A12", "S100A12", "ENSG00000163221", "not separately letter-graded",
     "peripheral (blood-myeloid) candidate; pruned brain MR direction-mixed (S100A12 direction conflict in replication)"),
    ("NAAA",    "NAAA",    "ENSG00000138744", "not separately letter-graded",
     "pruned MR cross-axis inconsistent (nominal protective-direction signals confined to the Timmers axis; adverse-direction estimates elsewhere non-nominal; no within-layer conflict per SI S8)"),
    ("ATP2B1",  "ATP2B1",  "ENSG00000070961", "retained, down-weighted",
     "blood benchmark: MR significant but colocalization uninformative (no outcome-window signal) - not candidate-grade"),
]

def read_csv(fn):
    with open(os.path.join(RES, fn), encoding="utf-8") as f:
        return list(csv.DictReader(f))

def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None

def fmt_p(p):
    return "%.2g" % p if p is not None else ""

# ---- 1. pruned brain MR (primary LD-pruned configuration) ----
# T5(第三轮审稿): 计数单位 = region×outcome 配对的主估计 (单工具 Wald ratio, 多工具 IVW);
# 多工具区域同对还含 MR Egger/加权中位数敏感性行, 不计入 estimates (NDUFA9 94 行 = 48 配对)
core = read_csv("mr_core_ldpruned.csv")
ukb = read_csv("mr_ukb_pilling_ldpruned.csv")
pruned = {}
for r in core + ukb:
    g = r["gene_symbol"]
    if g not in {g0 for g0, *_ in GENES}:
        continue
    a = pruned.setdefault(g, {"pairs": {}, "n": 0, "minp": None, "arg": ""})
    k = (r["region"], r["outcome"])
    a["pairs"].setdefault(k, []).append(r)
for g, a in pruned.items():
    a["n"] = len(a["pairs"])
    for (reg, out), rs in a["pairs"].items():
        cand = [x for x in rs if x["method"] == "Wald ratio"] or \
               [x for x in rs if x["method"] == "Inverse variance weighted"]
        p = fnum(cand[0].get("pval"))
        if p is not None and (a["minp"] is None or p < a["minp"]):
            a["minp"] = p
            a["arg"] = "%s / %s (%s)" % (reg.replace("Brain_", ""), out, cand[0]["method"])

# ---- 2. corrected genome-wide screen (per-gene rows by ENSG) ----
def screen_row(fn):
    out = {}
    for r in read_csv(fn):
        out[r["ensg"]] = r
    return out
sc_a = screen_row("gene_level_enrich_corrected.csv")   # vs GCST008598 extreme longevity
sc_t = screen_row("gene_level_timmers_corrected.csv")  # vs Timmers parental survival

# ---- 3. colocalization maxima ----
def coloc_max(fn, gene_key="gene"):
    agg = {}
    for r in read_csv(fn):
        g = r.get(gene_key)
        if g is None:
            continue
        h4, h3 = fnum(r.get("PP.H4")), fnum(r.get("PP.H3"))
        if h4 is None:
            continue
        a = agg.setdefault(g, [-1.0, -1.0])
        a[0] = max(a[0], h4); a[1] = max(a[1], h3)
    return agg
brain_coloc = {}
for fn, key in [("coloc_selenot_brain.csv", None),   # dedicated 17-dataset scan (all rows SELENOT)
                ("coloc_brain_3strong.csv", "gene"),
                ("coloc_newbatch.csv", "gene")]:
    if fn == "coloc_selenot_brain.csv":
        rows = read_csv(fn)
        h4 = max(fnum(r["PP.H4"]) for r in rows)
        h3 = max(fnum(r["PP.H3"]) for r in rows)
        brain_coloc["SELENOT"] = [h4, h3]
    else:
        for g, a in coloc_max(fn, key).items():
            b = brain_coloc.setdefault(g, [-1.0, -1.0])
            b[0] = max(b[0], a[0]); b[1] = max(b[1], a[1])
blood_coloc = coloc_max("coloc_all_30.csv", "gene")  # eQTLGen blood benchmark (vs GCST008598)

# ---- 4. per-layer states (Fig 5 / SI S8 encodings; manuscript overview) ----
BLOOD_STATE = {
    "SELENOT": "none (no qualifying blood instrument)",
    "NDUFB3":  "none",
    "NDUFA9":  "significant (blood benchmark; blood coloc max PP.H4 = 0.310)",
    "KALRN":   "significant (blood benchmark; blood coloc max PP.H4 = 0.461)",
    "FCGR2A":  "partial (blood coloc max PP.H4 = 0.009)",
    "SNTA1":   "significant (blood benchmark; blood coloc max PP.H4 = 0.262)",
    "S100A8":  "none", "S100A9": "none", "S100A12": "none", "NAAA": "none",
    "ATP2B1":  "partial (MR-significant; coloc uninformative - no outcome-window signal; not candidate-grade)",
}
BRAIN_COLOC_STATE = {
    "SELENOT": "uninformative (outcome windows contain no genome-wide-significant signal; shared-variant hypothesis untested)",
    "NDUFB3":  "none",
    "NDUFA9":  "partial (BrainSeq DLPFC PP.H4 = 0.407)",
    "KALRN":   "partial",
    "FCGR2A":  "none",
    "SNTA1":   "conflict (adverse-direction configuration; PP.H3-dominant reading per SI S8)",
    "S100A8":  "none", "S100A9": "none", "S100A12": "none",
    "NAAA":    "none",
    "ATP2B1":  "not tested in brain (blood-benchmark candidate; blood coloc uninformative)",
}
EXPR_AGE_STATE = {
    "SELENOT": "significant - replicated (GTEx donor-level FDR = 5.0e-5; GSE11882 FDR = 3.9e-8)",
}
SINGLE_CELL_STATE = "descriptive - localization only, not scored (SI Table S8)"
PQTL_STATE = {
    "SELENOT": "partial - pathway-level (opposite-direction nominal signals in SELENOP/TXNRD1/GPX1; no SELENOT cis-pQTL)",
}
PQTL_FCGR2A = "none (not mediated - no nominal signal reported)"

PRUNED_NOTE = {
    "SELENOT": "18 estimates (9 core + 9 UKB axes); direction tally 12/15 protective outside the GCST008598 family (descriptive, correlated tests); no BH-FDR survival (min FDR = 0.126)",
    "NDUFB3":  "6 estimates (cerebellum); all 6 protective-direction; 2 nominal (UKB father p = 0.026, combined p = 0.038)",
    "NDUFA9":  "48 primary estimates (one per region-outcome pair: Wald ratio for single-instrument regions, IVW otherwise; Egger/WM sensitivity rows not counted); no primary estimate nominal (min p = 0.061, substantia nigra / mothers lifespan); direction-mixed within the Timmers layer across regions (conflict cell per Fig 5 / SI S8)",
    "KALRN":   "6 estimates (hippocampus); none nominal; direction-mixed",
    "S100A12": "6 estimates (cortex); no nominal estimate (min p = 0.083, survival-90th, adverse-direction); Timmers and survival-90th tendencies adverse-direction but non-nominal; no conflict cell per SI S8 (conflict = adverse-direction signal within a layer)",
    "NAAA":    "55 estimates (10 regions); nominal signals confined to the Timmers axis (3 regions, protective-direction; within-layer direction-consistent across all 10 regions); survival-90th and UKB attained-age estimates adverse-direction but non-nominal (min p = 0.067, substantia nigra / survival-90th); cross-axis inconsistency is between layers, hence partial not conflict per SI S8",
    "FCGR2A":  "no LD-pruned qualifying instrument (absent from the pruned primary output)",
    "SNTA1":   "no LD-pruned qualifying instrument (absent from the pruned primary output)",
    "S100A8":  "no LD-pruned qualifying instrument (absent from the pruned primary output)",
    "S100A9":  "no LD-pruned qualifying instrument (absent from the pruned primary output)",
    "ATP2B1":  "no LD-pruned qualifying instrument (blood-benchmark nomination; not in the brain pruned output)",
}

hdr = ["gene_symbol", "legacy_symbol", "ensg", "tier_current", "tier_note",
       "pruned_brain_mr_n_estimates", "pruned_brain_mr_min_p", "pruned_brain_mr_min_p_setting",
       "pruned_brain_mr_note",
       "screen_corrected_gcst008598_rank_fdr", "screen_corrected_timmers_rank_fdr",
       "blood_mr_coloc_state", "brain_coloc_max_PP.H4", "brain_coloc_max_PP.H3",
       "brain_coloc_state", "expression_age_state", "single_cell_state", "plasma_pqtl_state"]
rows = [hdr]
for cur, legacy, ensg, tier, tnote in GENES:
    p = pruned.get(cur, {"n": 0, "minp": None, "arg": ""})
    ra = sc_a.get(ensg); rt = sc_t.get(ensg)
    sc_a_txt = "rank %s/18190, FDR %s" % (ra["rank"], "%.2g" % float(ra["fdr"])) if ra else "not graded"
    sc_t_txt = "rank %s/18391, FDR %s" % (rt["rank"], "%.2g" % float(rt["fdr"])) if rt else "not graded"
    bc = brain_coloc.get(cur, [None, None])
    expr = EXPR_AGE_STATE.get(cur, "none (not replicated across the two brain cohorts)")
    pq = PQTL_STATE.get(cur, PQTL_FCGR2A if cur == "FCGR2A" else "none")
    rows.append([
        cur, legacy, ensg, tier, tnote,
        p["n"], fmt_p(p["minp"]), p["arg"] if p["minp"] is not None else "",
        PRUNED_NOTE[cur],
        sc_a_txt, sc_t_txt,
        BLOOD_STATE[cur],
        "%.3f" % bc[0] if bc[0] is not None and bc[0] >= 0 else "n/a",
        "%.3f" % bc[1] if bc[1] is not None and bc[1] >= 0 else "n/a",
        BRAIN_COLOC_STATE[cur],
        expr, SINGLE_CELL_STATE, pq,
    ])

with open(OUT, "w", newline="", encoding="utf-8") as f:
    csv.writer(f).writerows(rows)
print("wrote", OUT, len(rows) - 1, "gene rows")
# 快速自检: SELENOT 剪枝列必须与稿件 Table 1 一致
sel = [r for r in rows[1:] if r[0] == "SELENOT"][0]
assert sel[5] == 18 and sel[6] == "0.0039", sel
assert "2289" in sel[9] and "3421" in sel[10], sel
assert sel[12] == "0.166" and sel[13] == "0.472", sel
print("self-check OK: SELENOT pruned n=18 min p=0.0039; screen 2289/3421; coloc maxH4=0.166")
