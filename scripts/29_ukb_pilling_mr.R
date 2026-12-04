# 29_ukb_pilling_mr.R — 四期补充: UKB 第三队列复制 (Pilling 2017 parental longevity)
# 暴露: results/gtex_signif_iv_b37.csv (5300 IV, 9 基因 × 13 脑区, key37)
# 结局: OpenGWAS ebi-a-GCST006701 (父亲 attained age, n=415,311)
#              ebi-a-GCST006696 (母亲 attained age, n=412,937)
#              ebi-a-GCST006697 (双亲合并 attained age Martingale, n=389,166)
# 注: GWAS Catalog 核实 — GCST006700 是父亲 age at death (n=317,652), 非 combined;
#     combined attained age (Martingale) 为 GCST006697。2026-12-02 修正映射。
# rsid: key37 -> rsid 反查 (variants_chrpos, 500/chunk), 缓存 results/iv_key2rsid.csv
# 注意: 暴露 id 必须按 "region_gene" 共享, 否则 mr() 按 SNP 拆组不池化 (脚本22/27教训)
# 输出: results/mr_ukb_pilling.csv
# 措辞约束: MR 结论表述为"因果一致/方向一致/nominal", 不作"确证"
suppressMessages({
  library(data.table)
  library(TwoSampleMR)
  library(ieugwasr)
})
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
setwd(base)

IV_CSV  <- file.path(res_dir, "gtex_signif_iv_b37.csv")
RS_CSV  <- file.path(res_dir, "iv_key2rsid.csv")
OUT_CSV <- file.path(res_dir, "mr_ukb_pilling.csv")
OUTCOMES <- c(father_attained = "ebi-a-GCST006701",
              mother_attained = "ebi-a-GCST006696",
              combined_attained = "ebi-a-GCST006697")

cat("=== 29_ukb_pilling_mr.R ===\n")
iv <- fread(IV_CSV)
cat("IV 行:", nrow(iv), "（", uniqueN(iv$ensg), "基因 × ", uniqueN(iv$region), "脑区）\n")

## 1. rsid 反查（有缓存直接用）
if (file.exists(RS_CSV)) {
  k2r <- fread(RS_CSV)
  cat("使用缓存 rsid 映射:", nrow(k2r), "\n")
} else {
  ukeys <- unique(iv$key37)
  cat("rsid 反查:", length(ukeys), "keys ...\n")
  k2r <- list()
  chunks <- split(ukeys, ceiling(seq_along(ukeys) / 500))
  for (ck in chunks) {
    r <- tryCatch(variants_chrpos(ck), error = function(e) NULL)
    if (!is.null(r) && nrow(r) > 0) {
      r <- as.data.table(r)
      k2r[[length(k2r) + 1]] <- r[, .(key = paste0(chr, ":", pos), rsid = name)]
    }
    Sys.sleep(1)
  }
  k2r <- unique(rbindlist(k2r, fill = TRUE))
  fwrite(k2r, RS_CSV)
  cat("rsid 反查成功:", nrow(k2r), "/", length(ukeys), "→ 已缓存\n")
}
iv[, rsid := k2r$rsid[match(key37, k2r$key)]]
iv_rs <- iv[!is.na(rsid)][!duplicated(paste0(region, "_", gene_symbol, "_", rsid))]
cat("带 rsid IV:", nrow(iv_rs), "（unique rsid:", uniqueN(iv_rs$rsid), "）\n")

## 2. 提取三个结局
odats <- lapply(names(OUTCOMES), function(nm) {
  cat("提取结局:", nm, OUTCOMES[[nm]], "...\n")
  d <- tryCatch(extract_outcome_data(snps = unique(iv_rs$rsid), outcomes = OUTCOMES[[nm]],
                                     proxies = FALSE),
                error = function(e) { cat("  提取失败:", conditionMessage(e), "\n"); NULL })
  if (!is.null(d)) d <- as.data.table(d)
  cat("  行数:", if (is.null(d)) 0 else nrow(d), "\n")
  list(name = nm, id = OUTCOMES[[nm]], dat = d)
})
odats <- Filter(function(x) !is.null(x$dat) && nrow(x$dat) > 0, odats)
cat("可用结局数:", length(odats), "\n")

## 3. MR per (gene × region) per outcome — 暴露 id = region_gene (共享)
mr_one <- function(ex, od, olabel) {
  e <- data.frame(
    SNP = ex$rsid, beta = ex$slope, se = ex$slope_se,
    effect_allele = ex$alt, other_allele = ex$ref,
    pval = ex$pval_nominal, Phenotype = ex$gene_symbol,
    id = paste0(ex$region[1], "_", ex$ensg[1]), stringsAsFactors = FALSE)
  e <- format_data(e, type = "exposure", min_pval = 1e-300)
  od <- od[SNP %in% ex$rsid]
  if (nrow(od) == 0) return(NULL)
  od <- data.frame(od)
  dat <- tryCatch(harmonise_data(e, od, action = 2), error = function(e) NULL)
  if (is.null(dat) || nrow(dat) == 0) return(NULL)
  nsnp <- length(unique(dat$SNP))
  methods <- if (nsnp == 1) "mr_wald_ratio" else
    c("mr_ivw", "mr_weighted_median", if (nsnp >= 3) "mr_egger_regression")
  r <- tryCatch(mr(dat, method_list = methods), error = function(e) NULL)
  if (is.null(r) || nrow(r) == 0) return(NULL)
  r$nsnp_harm <- nsnp
  r
}

rows <- list()
for (o in odats) {
  for (reg in unique(iv_rs$region)) {
    ex_r <- iv_rs[region == reg]
    for (g in unique(ex_r$ensg)) {
      ex <- ex_r[ensg == g]
      r <- tryCatch(mr_one(ex, o$dat, o$name), error = function(e) NULL)
      if (is.null(r)) next
      r$gene_symbol <- ex$gene_symbol[1]; r$ensg <- g; r$region <- reg
      r$outcome <- o$name
      rows[[length(rows) + 1]] <- r
    }
    cat("done:", o$name, reg, "\n")
  }
}
res <- rbindlist(rows, fill = TRUE)
cat("结果行:", nrow(res), "\n")
if (nrow(res)) {
  out <- res[, .(gene_symbol, ensg, region, outcome, method, nsnp = nsnp_harm, b, se, pval)]
  out[, fdr := p.adjust(pval, "BH"), by = outcome]
  setorder(out, pval)
  fwrite(out, OUT_CSV)
  cat("\n=== UKB Pilling MR top30 by p ===\n")
  print(head(out[, .(gene_symbol, region, outcome, method, nsnp,
                     b = round(b, 4), se = round(se, 4), p = signif(pval, 3), fdr = signif(fdr, 3))], 30))
}
cat("=== DONE ===\n")
