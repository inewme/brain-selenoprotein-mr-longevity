# 07_evidence_grade.R — L1 + L2 证据汇聚 → 根因候选分级表
#
# 分级定义（一期，L3 晚衰端未接入，二期补全后 A 级才为完整三线）：
#   A 三个证据线汇聚: L1 跨区 meta FDR<0.05 + L1' 佐证（血 FDR<0.05 或 年龄显著模块 hub）
#                    + L2 MR 显著（任一结局 nominal p<0.05）
#   B 两条证据线:     L1+L2，或 L1+L1'
#   C 单线证据:       仅列入观察名单
# MR 方向一致性: 随龄下调基因(z<0)若表达升高保护长寿(b_lon>0)或降低 AD 风险(b_ad<0)
#               → "下降有害"；反之为"上升有害"。措辞仅用"因果一致"，不写"确证"。
#
# 输入: results/ 下 DEG_GSE11882_meta_crossregion.csv, DEG_GSE103232_blood.csv,
#       wgcna_eigengene_age.csv, wgcna_modules.csv, wgcna_hubs.csv,
#       mr_longevity.csv, mr_ad.csv
# 输出: results/evidence_grade.csv

suppressMessages(library(data.table))
base <- "d:/code/bioinformatics/life/sl"
res  <- file.path(base, "results")
setwd(base)
cat("=== 07_evidence_grade.R ===\n")

need <- c("DEG_GSE11882_meta_crossregion.csv", "DEG_GSE103232_blood.csv",
          "wgcna_eigengene_age.csv", "wgcna_modules.csv",
          "mr_longevity.csv", "mr_ad.csv")
for (f in need) if (!file.exists(file.path(res, f))) stop("缺 ", f, " —— 请先跑完上游分析")

## ---- L1: 跨区 meta DEG ----
meta <- fread(file.path(res, "DEG_GSE11882_meta_crossregion.csv"))
meta <- meta[!grepl("///", gene_symbol)]

## L1': 全血 DEG 佐证
blood <- fread(file.path(res, "DEG_GSE103232_blood.csv"))
blood_sig <- blood[adj.P.Val < 0.05, unique(gene_symbol)]

## L1': 年龄显著 WGCNA 模块成员 / hub
me_age <- fread(file.path(res, "wgcna_eigengene_age.csv"))
sig_mods <- setdiff(sub("^ME", "", me_age$module[me_age$fdr < 0.05]), "grey")
cat("年龄显著模块:", paste(sig_mods, collapse = ", "), "\n")
gmod <- fread(file.path(res, "wgcna_modules.csv"))          # gene, module
gmod <- gmod[module %in% sig_mods]
hub_file <- file.path(res, "wgcna_hubs.csv")
hubs <- if (file.exists(hub_file)) fread(hub_file) else NULL

## ---- L2: MR（主方法 Wald/IVW，每基因取最显著行；含 hub 补批）----
pick_best <- function(f, label) {
  d <- fread(file.path(res, f))
  d <- d[method %in% c("Wald ratio", "Inverse variance weighted")]
  if (nrow(d) == 0) return(NULL)
  d <- d[, .(gene_symbol, outcome_label = label, b, se, pval, nsnp, egger_p)]
  d <- d[!duplicated(gene_symbol)]          # 已按 pval 排序输出
  setorder(d, pval)
  d
}
lon <- pick_best("mr_longevity.csv", "parental_longevity")
ad  <- pick_best("mr_ad.csv", "alzheimer")
if (file.exists(file.path(res, "mr_deelen_longevity.csv")))
  lon <- rbind(lon, pick_best("mr_deelen_longevity.csv", "survival_90th"))
if (file.exists(file.path(res, "mr_hubs_longevity.csv")))
  lon <- rbind(lon, pick_best("mr_hubs_longevity.csv", "parental_longevity"))
if (file.exists(file.path(res, "mr_hubs_ad.csv")))
  ad  <- rbind(ad,  pick_best("mr_hubs_ad.csv", "alzheimer"))
if (!is.null(lon)) lon <- lon[!duplicated(gene_symbol)]
if (!is.null(ad))  ad  <- ad[!duplicated(gene_symbol)]

## ---- 汇聚 ----
cand <- copy(meta[, .(gene_symbol, n_region, z_l1 = z, p_meta, fdr_meta)])
cand[, blood_sig := gene_symbol %in% blood_sig]
cand[, wgcna_module := gmod$module[match(gene_symbol, gmod$gene)]]
cand[, is_hub := gene_symbol %in% (if (!is.null(hubs)) hubs$gene else character())]

cand[, `:=`(
  mr_lon_b   = lon$b[match(gene_symbol, lon$gene_symbol)],
  mr_lon_p   = lon$pval[match(gene_symbol, lon$gene_symbol)],
  mr_lon_nsnp= lon$nsnp[match(gene_symbol, lon$gene_symbol)],
  mr_ad_b    = ad$b[match(gene_symbol, ad$gene_symbol)],
  mr_ad_p    = ad$pval[match(gene_symbol, ad$gene_symbol)],
  mr_ad_nsnp = ad$nsnp[match(gene_symbol, ad$gene_symbol)]
)]

# 方向一致性（因果一致 = MR 效应方向支持"该基因随龄变化对宿主有害"）：
#   dir_lon: z<0(随龄下调) & b>0(表达升高→寿命长) → 下降有害；z>0 & b<0 → 上升有害
#   dir_ad:  z>0(随龄上调) & b>0(表达升高→AD风险↑) → 上升有害；z<0 & b<0 → 下降有害
cand[, dir_lon := fcase(
  is.na(mr_lon_b), NA_character_,
  z_l1 < 0 & mr_lon_b > 0, "下降有害(表达保护长寿)",
  z_l1 > 0 & mr_lon_b < 0, "上升有害(表达损害长寿)",
  default = "方向相反")]
cand[, dir_ad := fcase(
  is.na(mr_ad_b), NA_character_,
  z_l1 > 0 & mr_ad_b > 0, "上升有害(表达升高AD风险)",
  z_l1 < 0 & mr_ad_b < 0, "下降有害(表达降低AD风险)",
  default = "方向相反")]

cand[, L1_meta := fdr_meta < 0.05]
cand[, L1_supp := blood_sig | (!is.na(wgcna_module) & is_hub)]
cand[, L2_mr   := (!is.na(mr_lon_p) & mr_lon_p < 0.05) |
                  (!is.na(mr_ad_p)  & mr_ad_p  < 0.05)]
# L2 因果一致 = 同一结局内"显著 且 方向为有害一致"（方向相反者只作 B 级反证锚点）
consist_lon <- cand$dir_lon %like% "^下降有害|^上升有害"
consist_ad  <- cand$dir_ad  %like% "^下降有害|^上升有害"
cand[, L2_consist := (!is.na(mr_lon_p) & mr_lon_p < 0.05 & consist_lon) |
                     (!is.na(mr_ad_p)  & mr_ad_p  < 0.05 & consist_ad)]

# MR FDR（各结局结果集内 BH 校正），便于看 L2 强度
if (!is.null(lon)) lon[, mr_lon_fdr := p.adjust(pval, "BH")]
if (!is.null(ad))  ad[,  mr_ad_fdr  := p.adjust(pval, "BH")]
cand[, `:=`(
  mr_lon_fdr = lon$mr_lon_fdr[match(gene_symbol, lon$gene_symbol)],
  mr_ad_fdr  = ad$mr_ad_fdr[match(gene_symbol, ad$gene_symbol)]
)]

cand[, n_lines := (L1_meta) + (L1_supp) + (L2_consist)]
cand[, grade := fcase(
  L1_meta & L1_supp & L2_consist, "A",
  n_lines >= 2, "B",
  default = "C")]

# 汇聚排序分数：跨区 -log10(p) 与 MR 最小 p 的组合
cand[, mr_p_min := pmin(mr_lon_p, mr_ad_p, na.rm = TRUE)]
cand[, score := -log10(p_meta) + ifelse(is.na(mr_p_min), 0, -log10(pmax(mr_p_min, 1e-300))) +
         2 * is_hub + 1 * blood_sig]
cand <- cand[order(grade, -score)]

fwrite(cand, file.path(res, "evidence_grade.csv"))

## ---- 摘要 ----
cat("\n分级计数: A =", sum(cand$grade == "A"),
    " B =", sum(cand$grade == "B"),
    " C =", sum(cand$grade == "C"), "\n\n")

cols <- c("grade", "gene_symbol", "n_region", "z_l1", "fdr_meta", "blood_sig",
          "wgcna_module", "is_hub", "mr_lon_b", "mr_lon_p", "mr_lon_fdr", "dir_lon",
          "mr_ad_b", "mr_ad_p", "mr_ad_fdr", "dir_ad")
cat("=== A 级候选 ===\n")
print(cand[grade == "A", ..cols])
cat("\n=== B 级 top20 ===\n")
print(head(cand[grade == "B", ..cols], 20))
cat("\n=== DONE: results/evidence_grade.csv ===\n")
