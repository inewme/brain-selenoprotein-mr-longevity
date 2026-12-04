# 18_phase3_summary.R — 三期方向3: 三强 + v4 新信号基因全证据线汇总
# 输入: evidence_grade / coloc_all_30 / gene_level_enrich / mr_deelen / mr_gtex_brain / DEG meta
# 输出: results/phase3_summary.csv
suppressMessages({ library(data.table) })
base <- "d:/code/bioinformatics/life/sl"
res <- file.path(base, "results")
cat("=== 18_phase3_summary.R ===\n")

grade <- fread(file.path(res, "evidence_grade.csv"))
mods <- fread(file.path(res, "wgcna_modules.csv"))
hubs <- fread(file.path(res, "wgcna_hubs.csv"))
coloc <- fread(file.path(res, "coloc_all_30.csv"))
gl <- fread(file.path(res, "gene_level_enrich.csv"))
meta <- fread(file.path(res, "DEG_GSE11882_meta_crossregion.csv"))
mrd <- tryCatch(fread(file.path(res, "mr_deelen_longevity.csv")), error = function(e) NULL)
mrg <- tryCatch(fread(file.path(res, "mr_gtex_brain.csv")), error = function(e) NULL)

## 模块分配表结构适配
mcols <- names(mods)
gene_col <- intersect(c("gene", "gene_symbol", "geneName"), mcols)[1]
mod_col <- intersect(c("module", "moduleColor", "colors"), mcols)[1]
mods <- mods[, .(gene = get(gene_col), module = get(mod_col))]

## 对象集
targets <- c("KALRN", "NDUFA9", "SNTA1", "ATP2B1", "MAP1LC3A", "FCGR2A",
             "PPEF2", "NAAA", "SELENOT", "NDUFB3", "SOCS3", "S100A8", "S100A9",
             "S100A12", "CAMK4", "TAF4B", "MEST")

s <- data.table(gene = targets)
# L1 meta
s[, l1_z := meta$z[match(gene, meta$gene_symbol)]]
s[, l1_fdr_meta := meta$fdr_meta[match(gene, meta$gene_symbol)]]
# WGCNA
s[, module := mods$module[match(gene, mods$gene)]]
s[, is_hub := gene %in% hubs$gene]
# Deelen MR (Wald/IVW 主行)
if (!is.null(mrd)) {
  mrd_main <- mrd[method %in% c("Wald ratio", "Inverse variance weighted")]
  mrd_main <- mrd_main[order(pval)][, head(.SD, 1), by = gene_symbol]
  s[, mr_deelen_b := mrd_main$b[match(gene, mrd_main$gene_symbol)]]
  s[, mr_deelen_p := mrd_main$pval[match(gene, mrd_main$gene_symbol)]]
}
# GTEx 脑 MR (全脑区最小 p)
if (!is.null(mrg)) {
  mrg_min <- mrg[order(pval)][, head(.SD, 1), by = gene_symbol]
  s[, mr_gtex_p := mrg_min$pval[match(gene, mrg_min$gene_symbol)]]
  s[, mr_gtex_region := mrg_min$region[match(gene, mrg_min$gene_symbol)]]
  s[, mr_gtex_fdr := mrg_min$fdr[match(gene, mrg_min$gene_symbol)]]
}
# coloc
s[, coloc_H4 := coloc$PP.H4[match(gene, coloc$gene)]]
s[, coloc_nsnp := coloc$n_snp[match(gene, coloc$gene)]]
# v4 gene-level (全基因组背景)
s[, v4_z := gl$z[match(gene, gl$gene)]]
s[, v4_p := gl$p_norm[match(gene, gl$gene)]]
s[, v4_nsnp := gl$n_snp[match(gene, gl$gene)]]
# 一期 grade
s[, grade_p1 := grade$grade[match(gene, grade$gene_symbol)]]

setorder(s, -v4_z)
fwrite(s, file.path(res, "phase3_summary.csv"))
print(s, digits = 3)
cat("=== DONE ===\n")