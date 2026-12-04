# 16_pqtl_mr.R — pQTL 暴露 MR（蛋白层面因果一致，方向 3）
# 暴露: Sun BB 2018 prot-a-* tophits（cis ±1Mb 过滤，GRCh37）
# 结局 A: GCST008598 本地（b37 chr:pos join，复用 08 基建）
# 结局 B: ebi-a-GCST006699 母亲寿命（API by rsid）
# 输出: results/mr_pqtl.csv
suppressMessages({
  library(ieugwasr); library(TwoSampleMR); library(data.table)
})
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results"); ref_dir <- file.path(base, "data/ref")
setwd(base)

tg <- fread(file.path(res_dir, "pqtl_targets.csv"))
tg <- tg[gene %in% c("CD63", "IL6ST", "FCGR2A", "ACACB", "MAPK9", "NDUFB8")]
cat("pQTL 暴露:", nrow(tg), "\n")

## 基因 b37 位置（gencode v44 b38 → liftOver b37 预计算，见 13 脚本基建；硬编码省内存）
gpos <- data.table(
  gene = c("FCGR2A", "IL6ST", "MAPK9", "NDUFB8", "CD63", "ACACB"),
  chr  = c("1", "5", "5", "10", "12", "12"),
  pos  = c(161475220L, 55230923L, 179660143L, 102283497L, 56119107L, 109554392L))
cat("基因 b37 位置:", nrow(gpos), "\n")

## 结局只读所需列，读入后立即粗筛染色体
out_all <- fread(file.path(ref_dir, "GCST008598_Results_90th_percentile.txt.gz"),
                 select = c("SNP", "Chr", "Position", "Beta", "SE", "P-value",
                            "EA", "NEA", "EAF", "Effective_N"), showProgress = FALSE)
out_all <- out_all[Chr %in% unique(gpos$chr)]
out_all[, key := paste0(Chr, ":", Position)]

rows <- list()
for (i in seq_len(nrow(tg))) {
  g <- tg$gene[i]; pid <- tg$id[i]
  gp <- gpos[gene == g]
  if (!nrow(gp)) { cat(sprintf("[%s] 无 b37 位置\n", g)); next }
  th <- tryCatch(tophits(pid, pval = 5e-8), error = function(e) NULL)
  if (is.null(th) || nrow(th) == 0) { cat(sprintf("[%s] 无 tophits\n", g)); next }
  th <- th[!duplicated(th$rsid), ]
  th <- as.data.table(th)  # tophits 返回 tibble，:= 需 data.table
  # cis 过滤 ±1Mb（tophits 列: chr/position/rsid/ea/nea/eaf/beta/se/p/n）
  cis <- th[sub("chr", "", th$chr) == gp$chr &
            abs(as.numeric(th$position) - gp$pos) <= 1e6, ]
  cat(sprintf("[%s] %s: tophits %d, cis %d\n", g, pid, nrow(th), nrow(cis)))
  if (nrow(cis) == 0) next
  ## 暴露
  e <- format_data(data.frame(
    SNP = cis$rsid, beta = cis$beta, se = cis$se,
    effect_allele = cis$ea, other_allele = cis$nea,
    eaf = cis$eaf, pval = cis$p, samplesize = cis$n,
    Phenotype = g, id = pid, stringsAsFactors = FALSE),
    type = "exposure", min_pval = 1e-300)
  if (is.null(e) || nrow(e) == 0) next
  ## 结局 A: 本地 GCST008598（rsid -> chr:pos）
  ks <- tryCatch(variants_rsid(e$SNP), error = function(e) NULL)
  if (is.null(ks) || nrow(ks) == 0) next
  vm <- as.data.table(ks)[, .(rsid = name, key = paste0(chr, ":", pos))]
  vm <- unique(vm)
  o8 <- out_all[key %in% vm$key]
  o8[, SNP := vm$rsid[match(key, vm$key)]]
  o8 <- o8[!is.na(SNP)][, .(SNP, beta = Beta, se = SE, pval = `P-value`,
                            effect_allele = toupper(EA), other_allele = toupper(NEA),
                            eaf = EAF, samplesize = Effective_N,
                            Phenotype = "survival_90th", id = "GCST008598")]
  o8 <- unique(o8, by = "SNP")
  dA <- tryCatch(harmonise_data(e, format_data(as.data.frame(o8), type = "outcome"), action = 2),
                 error = function(e) NULL)
  if (!is.null(dA) && nrow(dA)) {
    ns <- length(unique(dA$SNP))
    r <- tryCatch(mr(dA, method_list = if (ns == 1) "mr_wald_ratio" else c("mr_ivw", "mr_weighted_median")), error = function(e) NULL)
    if (!is.null(r) && nrow(r)) { r$gene <- g; r$outcome <- "GCST008598_survival90"; rows[[length(rows)+1]] <- as.data.frame(r) }
  }
  ## 结局 B: ebi-a 母亲寿命
  oB <- tryCatch(extract_outcome_data(snps = e$SNP, outcomes = "ebi-a-GCST006699", proxies = FALSE), error = function(e) NULL)
  if (!is.null(oB) && nrow(oB)) {
    dB <- tryCatch(harmonise_data(e, oB, action = 2), error = function(e) NULL)
    if (!is.null(dB) && nrow(dB)) {
      ns <- length(unique(dB$SNP))
      r <- tryCatch(mr(dB, method_list = if (ns == 1) "mr_wald_ratio" else c("mr_ivw", "mr_weighted_median")), error = function(e) NULL)
      if (!is.null(r) && nrow(r)) { r$gene <- g; r$outcome <- "mothers_lifespan"; rows[[length(rows)+1]] <- as.data.frame(r) }
    }
  }
}
res <- if (length(rows)) rbindlist(rows, fill = TRUE) else NULL
if (!is.null(res) && nrow(res)) {
  res[, fdr := p.adjust(pval, "BH")]
  setorder(res, pval)
  fwrite(res, file.path(res_dir, "mr_pqtl.csv"))
  cat("\n=== pQTL MR ===\n")
  print(res[method %in% c("Wald ratio", "Inverse variance weighted"),
            .(gene, outcome, nsnp, b = round(b, 3), pval = signif(pval, 3), fdr = signif(fdr, 3))])
}
cat("=== DONE ===\n")
