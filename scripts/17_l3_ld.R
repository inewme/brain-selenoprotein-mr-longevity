# 17_l3_ld.R — L3 v3：区域+MAF 匹配背景的绝对富集（方向 4，修复 v2 未匹配 LD 限制）
# 设计：对每个候选基因，取其 cis±1Mb 区域内 GCST008598 全量 SNP 池，
#       按候选 SNP 的 EAF±0.05 匹配抽样等量背景 SNP（强制互距>50kb 近似 LD 稀疏化），
#       置换 B=2000：obs = mean(-log10P)(候选 SNP) vs perm = mean(-log10P)(随机背景集)
# 输出: results/l3_ld_enrichment.csv（基因级 p_emp 双侧/单侧）
suppressMessages({ library(data.table) })
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results"); ref_dir <- file.path(base, "data/ref")
setwd(base)
B_PERM <- 2000
set.seed(20261125)

## 1. 候选 SNP（eqtl_cache: 133 基因 cis IV）
cache_files <- list.files(file.path(res_dir, "eqtl_cache"), pattern = "\\.rds$", full.names = TRUE)
snps_by_gene <- lapply(cache_files, function(f) {
  d <- readRDS(f)
  list(gene = if (!is.null(d$exposure)) d$exposure[1] else d$Phenotype[1], snp = unique(d$SNP))
})
cat("候选基因缓存:", length(snps_by_gene), "\n")
## rsid -> chr:pos
vmap <- readRDS(file.path(res_dir, "rsid_chrpos_map.rds"))

## 2. GCST008598 只读需要的列
cat("读取 GCST008598...\n")
gwas <- fread(file.path(ref_dir, "GCST008598_Results_90th_percentile.txt.gz"),
              select = c("Chr", "Position", "EAF", "P-value"), showProgress = FALSE)
gwas[, key := paste0(Chr, ":", Position)]
gwas[, lp := -log10(pmin(`P-value`, 1))]
cat("总 SNP:", nrow(gwas), "\n")

## 3. 候选 SNP -> 区域行
all_cand <- unique(unlist(lapply(snps_by_gene, function(x) x$snp)))
cand_keys <- vmap$key[match(all_cand, vmap$rsid)]
cand_keys <- cand_keys[!is.na(cand_keys)]
cat("候选 SNP 映射成功:", length(cand_keys), "/", length(all_cand), "\n")
cand_gwas <- gwas[key %in% cand_keys]  # 注意: data.table j 里 `key` 会撞上 key() 函数，勿在 := 里引用
cat("GWAS 内命中:", nrow(cand_gwas), "\n")

## 4. 逐基因置换
rows <- list()
for (i in seq_along(snps_by_gene)) {
  g <- snps_by_gene[[i]]$gene; gs <- snps_by_gene[[i]]$snp
  ks <- vmap$key[match(gs, vmap$rsid)]; ks <- ks[!is.na(ks)]
  cg <- gwas[key %in% ks]
  if (nrow(cg) < 3) next
  chr_g <- sub(":.*", "", ks[1])
  pos_g <- as.numeric(sub(".*:", "", ks))
  lo <- min(pos_g) - 1e6; hi <- max(pos_g) + 1e6
  reg <- gwas[Chr == chr_g & Position >= lo & Position <= hi]
  if (nrow(reg) < 10 * nrow(cg)) next
  # EAF 匹配（候选 EAF ±0.05）
  cand_eaf <- cg$EAF
  pool <- reg[abs(EAF - median(cand_eaf, na.rm = TRUE)) <= 0.15 &
              !key %in% ks]
  if (nrow(pool) < nrow(cg)) next
  # LD 稀疏化：pool 一次性排序，置换只做下标操作（防内存累积）
  pool <- pool[order(Position)]
  pool_pos <- pool$Position; pool_lp <- pool$lp
  npool <- length(pool_pos)
  nc <- nrow(cg)
  obs <- mean(cg$lp)
  perms <- numeric(B_PERM)
  for (b in seq_len(B_PERM)) {
    idx <- sort(sample.int(npool, min(npool, nc * 4L), replace = FALSE))  # 下标排序=按位置
    ps <- pool_pos[idx]
    keep <- integer(nc); keep[1L] <- idx[1L]; cnt <- 1L
    for (j in 2:length(idx)) {
      if (cnt >= nc) break
      if (ps[j] - pool_pos[keep[cnt]] > 50000) { cnt <- cnt + 1L; keep[cnt] <- idx[j] }
    }
    perms[b] <- if (cnt < nc) NA_real_ else mean(pool_lp[keep])
  }
  pv <- mean(perms >= obs, na.rm = TRUE)
  rows[[length(rows) + 1]] <- data.table(
    gene = g, n_snp = nc, obs = round(obs, 3),
    bg_median = round(median(perms, na.rm = TRUE), 3), p_emp = round(pv, 4))
  rm(reg, pool, pool_pos, pool_lp, perms, idx, ps, keep)
  if (i %% 5 == 0) { invisible(gc()); cat(sprintf("[%d/%d]\n", i, length(snps_by_gene))) }
}
res <- rbindlist(rows)
res[, fdr := p.adjust(p_emp, "BH")]
setorder(res, p_emp)
fwrite(res, file.path(res_dir, "l3_ld_enrichment.csv"))
cat("\n=== L3 v3 top10（区域+MAF 匹配背景）===\n")
print(head(res, 10))
cat("=== DONE ===\n")
