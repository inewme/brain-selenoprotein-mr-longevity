# 11_l3_enrichment.R — L3-lite 晚衰端：候选基因 cis-eQTL 在长寿 GWAS 中的富集
# 设计 v2: 池化置换——把所有候选基因的 eQTL SNP 汇成一个池（同一变异类，
#          覆盖度/EAF 天然匹配），按基因标签置换检验某基因的 mean(-log10P)
#          是否显著高于池内其他候选 → 基因级相对富集
#          （v1 用全基因组随机背景因变异类错配导致 133/134 全阳，已废弃）
# 输入: data/ref/GCST008598_Results_90th_percentile.txt.gz,
#       results/rsid_chrpos_map.rds, results/eqtl_cache/*.rds,
#       data/ref/gencode.v44.annotation.gtf.gz
# 输出: results/l3_enrichment.csv
# 限制: 相对富集（候选间排序），不是对外部背景的绝对富集；LD 未匹配

suppressMessages({library(data.table)})

base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
ref_dir <- file.path(base, "data/ref")
setwd(base)

cat("=== 11_l3_enrichment.R (v2 池化置换) ===\n")

## 1. 候选基因 -> eQTL SNP -> chr:pos -> 池
vmap <- readRDS(file.path(res_dir, "rsid_chrpos_map.rds"))

cache_files <- list.files(file.path(res_dir, "eqtl_cache"), pattern = "\\.rds$")
cat("缓存基因数:", length(cache_files), "\n")
pool <- list()
for (f in cache_files) {
  ensg <- sub("\\.rds$", "", f)
  exp <- tryCatch(readRDS(file.path(res_dir, "eqtl_cache", f)), error = function(e) NULL)
  if (is.null(exp) || nrow(exp) == 0) next
  ks <- vmap$key[match(exp$SNP, vmap$rsid)]
  ks <- ks[!is.na(ks)]
  if (length(ks) >= 3) pool[[length(pool) + 1]] <- data.table(ensg = ensg, pos_key = ks)
}
pool <- unique(rbindlist(pool))
cat("池 SNP:", nrow(pool), "  基因:", uniqueN(pool$ensg), "\n")

## 2. GCST008598 统计量
cat("读取 GCST008598 ...\n")
out_all <- fread(file.path(ref_dir, "GCST008598_Results_90th_percentile.txt.gz"),
                 select = c("Chr", "Position", "Beta", "P-value"), showProgress = FALSE)
out_all[, key := paste0(Chr, ":", Position)]
out_all <- out_all[, .(key, beta = Beta,
                       stat = -log10(pmin(`P-value`, 1)))]
cat("结局 SNP:", nrow(out_all), "\n")
pool <- out_all[pool, on = .(key = pos_key), nomatch = 0L]
if ("pos_key" %in% names(pool)) pool[, pos_key := NULL]
cat("池内匹配结局:", nrow(pool), "\n")

## 3. 池内置换检验
set.seed(20261125)
B <- 2000
pool_stat <- pool$stat
rows <- list()
for (ensg in unique(pool$ensg)) {
  st <- pool$stat[pool$ensg == ensg]
  bt <- pool$beta[pool$ensg == ensg]
  m <- length(st)
  if (m < 3) next
  obs <- mean(st)
  rnd <- vapply(seq_len(B), function(i) mean(sample(pool_stat, m, replace = TRUE)), numeric(1))
  p_emp <- (sum(rnd >= obs) + 1) / (B + 1)
  rows[[length(rows) + 1]] <- data.table(
    ensg = ensg, n_snp = m, stat_obs = obs, stat_bg = mean(rnd),
    stat_bg_sd = sd(rnd), p_emp = p_emp, mean_beta = mean(bt))
}
res <- rbindlist(rows)
cat("检验基因:", nrow(res), "\n")

## 4. ENSG -> symbol
gt <- fread(file.path(ref_dir, "gencode.v44.annotation.gtf.gz"), header = FALSE,
            skip = 3, sep = "\t", select = c(3, 9),
            col.names = c("type", "attr"), showProgress = FALSE)
s2e <- data.table(
  ensg = sub("\\.[0-9]+$", "", sub('^.*gene_id "([^"]+)".*$', "\\1", gt[type == "gene"]$attr)),
  gene_symbol = sub('^.*gene_name "([^"]+)".*$', "\\1", gt[type == "gene"]$attr))
rm(gt); invisible(gc())
s2e <- unique(s2e)
res <- s2e[res, on = "ensg"]
res[, fdr := p.adjust(p_emp, "BH")]
res[, direction := fifelse(mean_beta > 0, "候选eQTL等位与更长存活相关(+)",
                           "候选eQTL等位与更短存活相关(-)")]
setorder(res, p_emp)
fwrite(res, file.path(res_dir, "l3_enrichment.csv"))

cat("\n=== L3-lite 池内富集 top15 ===\n")
print(head(res[, .(gene_symbol, n_snp, stat_obs, stat_bg, p_emp, fdr,
                   mean_beta, direction)], 15))
cat("\nFDR<0.05:", sum(res$fdr < 0.05), "/", nrow(res), "个基因\n")
cat("=== DONE ===\n")
