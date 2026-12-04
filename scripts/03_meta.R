# 03_meta.R — GSE11882 跨脑区年龄 DEG 整合（Stouffer 合并）
# 输入: results/GSE11882_all_results.rds（02_dea.R 产出）
# 输出: results/DEG_GSE11882_meta_crossregion.csv
suppressPackageStartupMessages(library(data.table))

res_dir <- 'D:/code/bioinformatics/life/sl/results'
all_res <- readRDS(file.path(res_dir, 'GSE11882_all_results.rds'))

# 按 gene_symbol 聚合: 每区每基因取最显著探针
dt <- rbindlist(all_res, idcol = 'region')
dt <- dt[!is.na(gene_symbol) & gene_symbol != '']
dt_best <- dt[, .SD[which.min(P.Value)], by = .(region, gene_symbol)]

# Stouffer 合并（按各脑区样本量加权）: z = sum(w_i * z_i) / sqrt(sum(w_i^2))
n_map <- c('entorhinal cortex' = 39, 'hippocampus' = 43,
           'postcentral gyrus' = 43, 'superior frontal gyrus' = 48)
dt_best[, n := n_map[region]]
dt_best[, z := qnorm(pmax(P.Value / 2, 1e-300), lower.tail = FALSE) * sign(logFC)]
meta <- dt_best[, .(n_region = .N,
                    z = sum(n * z) / sqrt(sum(n^2)),
                    n_up = sum(logFC > 0),
                    min_p = min(P.Value)),
                by = gene_symbol]
meta[, p_meta := 2 * pnorm(-abs(z))]
meta[, fdr_meta := p.adjust(p_meta, 'BH')]
meta <- meta[order(p_meta)]
fwrite(meta, file.path(res_dir, 'DEG_GSE11882_meta_crossregion.csv'))

shared <- meta[n_region >= 2]
cat(sprintf('跨脑区共享年龄 DEG (≥2 区, FDR<0.05): %d\n', sum(shared$fdr_meta < 0.05)))
cat(sprintf('全部 4 区一致 (FDR<0.05): %d\n', sum(meta[n_region == 4]$fdr_meta < 0.05)))

cat('\n--- Top 20 跨脑区一致性上调基因 ---\n')
top <- shared[fdr_meta < 0.05][order(-z)][1:20]
print(top[, .(gene_symbol, n_region, n_up, z, p_meta, fdr_meta)])
cat('\n--- Top 20 跨脑区一致性下调基因 ---\n')
top2 <- shared[fdr_meta < 0.05][order(z)][1:20]
print(top2[, .(gene_symbol, n_region, n_up, z, p_meta, fdr_meta)])
cat('=== DONE ===\n')
