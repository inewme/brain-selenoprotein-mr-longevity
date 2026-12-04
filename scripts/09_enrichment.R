# 09_enrichment.R — MSigDB Hallmark 富集（GSEA + ORA）
# 输入: DEG_GSE11882_meta_crossregion.csv（按 z 排序做 GSEA）
#       DEG_GSE103232_blood.csv（按 t 排序做 GSEA）
#       wgcna_modules.csv + wgcna_eigengene_age.csv（年龄显著模块 ORA）
# 输出: results/enrich_meta.csv, enrich_blood.csv, enrich_wgcna_modules.csv
suppressMessages({library(fgsea); library(msigdbr); library(data.table)})
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
setwd(base)
cat("=== 09_enrichment.R ===\n")

## Hallmark 基因集（symbol）
h <- msigdbr(species = "Homo sapiens", collection = "H")
pathways <- split(h$gene_symbol, h$gs_name)
cat("Hallmark 通路数:", length(pathways), "\n")

## 1. 脑跨区 meta GSEA（z 排序，全谱）
meta <- fread(file.path(res_dir, "DEG_GSE11882_meta_crossregion.csv"))
meta <- meta[!grepl("///", gene_symbol)]
meta <- meta[!duplicated(gene_symbol)]
stats_meta <- setNames(meta$z, meta$gene_symbol)
stats_meta <- sort(stats_meta, decreasing = TRUE)
set.seed(1)
fg_meta <- fgseaMultilevel(pathways, stats = stats_meta, minSize = 10, maxSize = 600)
fg_meta[, leadingEdge := sapply(leadingEdge, paste, collapse = ";")]
fg_meta <- fg_meta[order(padj)]
fwrite(fg_meta[, .(pathway, NES, pval, padj, size, leadingEdge)],
       file.path(res_dir, "enrich_meta.csv"))
cat("\n--- 脑 meta GSEA top10 ---\n")
print(head(fg_meta[, .(pathway, NES, pval, padj)], 10))

## 2. 全血 GSEA
blood <- fread(file.path(res_dir, "DEG_GSE103232_blood.csv"))
blood <- blood[!duplicated(gene_symbol)]
stats_b <- setNames(blood$t, blood$gene_symbol)
stats_b <- sort(stats_b, decreasing = TRUE)
set.seed(1)
fg_b <- fgseaMultilevel(pathways, stats = stats_b, minSize = 10, maxSize = 600)
fg_b[, leadingEdge := sapply(leadingEdge, paste, collapse = ";")]
fg_b <- fg_b[order(padj)]
fwrite(fg_b[, .(pathway, NES, pval, padj, size, leadingEdge)],
       file.path(res_dir, "enrich_blood.csv"))
cat("\n--- 血 GSEA top10 ---\n")
print(head(fg_b[, .(pathway, NES, pval, padj)], 10))

## 3. WGCNA 年龄显著模块 ORA（fora, 背景 = 建网全部 8000 基因）
gmod <- fread(file.path(res_dir, "wgcna_modules.csv"))          # gene, module
me_age <- fread(file.path(res_dir, "wgcna_eigengene_age.csv"))
sig_mods <- setdiff(sub("^ME", "", me_age$module[me_age$fdr < 0.05]), "grey")
ora <- do.call(rbind, lapply(sig_mods, function(m) {
  gm <- gmod[module == m]$gene
  r <- fora(pathways, genes = gm, universe = unique(gmod$gene))
  r$module <- m
  r
}))
ora <- ora[order(padj)]
if ('overlapGenes' %in% names(ora)) {
  ora$overlapGenes <- sapply(ora$overlapGenes, paste, collapse = ';')
}
keep_cols <- intersect(c('module', 'pathway', 'overlap', 'size', 'pval', 'padj',
                         'overlapGenes', 'overlap_genes'), names(ora))
fwrite(ora[, ..keep_cols], file.path(res_dir, 'enrich_wgcna_modules.csv'))
cat("\n--- WGCNA 模块 ORA top15 ---\n")
print(head(ora[, .(module, pathway, overlap, pval, padj)], 15))
cat("\n=== DONE ===\n")
