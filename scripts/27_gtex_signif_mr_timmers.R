# 27_gtex_signif_mr_timmers.R — 四期: 独立队列复制 2/2 — 脑 eQTL IV × Timmers 2019 父母寿命
# 暴露: results/gtex_signif_iv_b37.csv (三期 22 号已 liftOver b37 的 GTEx signif IV)
# 结局: Timmers lifegen 本地 (GRCh37, beta1 = log hazard protection, 正向=保护)
# join: GTEx key37 (chr:pos) <-> Timmers snpid (chr:pos) + pos 校验
# 输出: results/mr_gtex_signif_timmers.csv
# 措辞约束: MR 结论表述为"因果一致/方向一致/nominal", 不作"确证"
suppressMessages({
  library(data.table)
  library(TwoSampleMR)
})
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
ref_dir <- file.path(base, "data/ref")
setwd(base)

FL_TIM <- file.path(ref_dir, "lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz")
IV_CSV <- file.path(res_dir, "gtex_signif_iv_b37.csv")
OUT_CSV <- file.path(res_dir, "mr_gtex_signif_timmers.csv")
cat("=== 27_gtex_signif_mr_timmers.R ===\n")

iv37 <- fread(IV_CSV)
cat("IV 行:", nrow(iv37), "（", uniqueN(iv37$ensg), "基因 × ", uniqueN(iv37$region), "脑区）\n")

## 1. Timmers 全表 (join 所需列)
cat("读取 Timmers ...\n")
tim <- fread(FL_TIM, showProgress = FALSE,
             select = c("rsid", "snpid", "chr", "pos", "a1", "a0", "n", "freq1", "beta1", "se", "p"))
tim <- tim[!is.na(pos) & !is.na(beta1)]
tim[, key := paste0(chr, ":", pos)]
tim <- tim[!duplicated(key)]
cat("Timmers SNPs:", nrow(tim), "\n")

## 2. join IV
oc <- tim[key %in% iv37$key37]
cat("Timmers 覆盖 IV:", nrow(oc), "/", nrow(iv37), "\n")
rm(tim); invisible(gc())

## 3. MR per (gene × region) — 暴露 id 必须按"脑区_基因"共享, 否则 mr() 按 SNP 拆组不池化
mr_one <- function(ex, oc, iv_label) {
  m <- match(ex$key37, oc$key)
  o <- data.frame(
    SNP = ex$variant_id,
    beta = oc$beta1[m], se = oc$se[m],
    effect_allele = toupper(oc$a1[m]), other_allele = toupper(oc$a0[m]),
    eaf = oc$freq1[m], samplesize = oc$n[m],
    Phenotype = "timmers_lifespan", id = "timmers_lifespan",
    stringsAsFactors = FALSE)
  keep <- !is.na(o$SNP) & !is.na(o$beta)
  o <- o[keep, ]
  if (nrow(o) == 0) return(NULL)
  o <- format_data(o, type = "outcome")
  e <- data.frame(
    SNP = ex$variant_id, beta = ex$slope, se = ex$slope_se,
    effect_allele = ex$alt, other_allele = ex$ref,
    pval = ex$pval_nominal, Phenotype = ex$gene_symbol, id = iv_label,
    stringsAsFactors = FALSE)
  e <- format_data(e, type = "exposure", min_pval = 1e-300)
  dat <- tryCatch(harmonise_data(e, o, action = 2), error = function(e) NULL)
  if (is.null(dat) || nrow(dat) == 0) return(NULL)
  nsnp <- length(unique(dat$SNP))
  methods <- if (nsnp == 1) "mr_wald_ratio" else
    c("mr_ivw", "mr_weighted_median", if (nsnp >= 3) "mr_egger_regression")
  r <- tryCatch(mr(dat, method_list = methods), error = function(e) NULL)
  if (is.null(r) || nrow(r) == 0) return(NULL)
  r$nsnp_harm <- nsnp
  r
}

iv37[, iv_id := paste0(region, "_", variant_id)]
rows <- list()
for (reg in unique(iv37$region)) {
  ex_r <- iv37[region == reg]
  for (g in unique(ex_r$ensg)) {
    ex <- ex_r[ensg == g]
    r <- mr_one(ex, oc, paste0(reg, "_", g))
    if (is.null(r)) next
    r$gene_symbol <- ex$gene_symbol[1]
    r$ensg <- g
    r$region <- reg
    rows[[length(rows) + 1]] <- r
  }
  cat("done:", reg, "\n")
}
res <- rbindlist(rows, fill = TRUE)
cat("结果行:", nrow(res), "\n")
if (nrow(res)) {
  out <- res[, .(gene_symbol, ensg, region, outcome = "timmers_lifespan",
                 method, nsnp = nsnp_harm, b, se, pval)]
  out[, fdr := p.adjust(pval, "BH")]
  setorder(out, pval)
  fwrite(out, OUT_CSV)
  cat("\n=== Timmers 脑 MR top25 by p ===\n")
  print(head(out[, .(gene_symbol, region, method, nsnp, b, se, pval, fdr)], 25))
}
cat("=== DONE ===\n")
