# 53_ukb_pilling_ldpruned_mr.R — 五期: UKB 三轴 attainment 结局 × LD 剪枝 IV（审稿 M1/M2 配套修复）
# 暴露: results/gtex_signif_iv_b37_ldpruned.csv (52 号脚本剪枝, r2<0.01, kb=10000)
# 结局: OpenGWAS ebi-a-GCST006701 (父亲 attained age, hazard 尺度)
#              ebi-a-GCST006696 (母亲 attained age, hazard 尺度)
#              ebi-a-GCST006697 (双亲合并 attained age, hazard 尺度)
# 输出: results/mr_ukb_pilling_ldpruned.csv
# 措辞约束: MR 结论表述为"因果一致/方向一致/nominal", 不作"确证"
suppressMessages({
  library(data.table)
  library(TwoSampleMR)
})
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
setwd(base)

IV_PRUN  <- file.path(res_dir, "gtex_signif_iv_b37_ldpruned.csv")
RS_CSV   <- file.path(res_dir, "iv_key2rsid.csv")
OUT_CSV  <- file.path(res_dir, "mr_ukb_pilling_ldpruned.csv")
OUTCOMES <- c(father_attained = "ebi-a-GCST006701",
              mother_attained = "ebi-a-GCST006696",
              combined_attained = "ebi-a-GCST006697")

cat("=== 53_ukb_pilling_ldpruned_mr.R ===\n")
iv <- fread(IV_PRUN)
k2r <- fread(RS_CSV)
iv[, rsid := k2r$rsid[match(key37, k2r$key)]]
iv_rs <- iv[!is.na(rsid) & rsid != ""][!duplicated(paste0(region, "_", gene_symbol, "_", rsid))]
cat("剪枝后带 rsid IV:", nrow(iv_rs), "（unique rsid:", uniqueN(iv_rs$rsid), "）\n")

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

HARMUKB <- data.table()  # harmonised 明细 (SI 用)
mr_one <- function(ex, od, nm_out) {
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
  # harmonised 明细（第二轮审稿 SI 用, N2④）; 用列交集避免列缺失时报错
  KEEP_COLS <- c("SNP", "beta.exposure", "se.exposure", "beta.outcome", "se.outcome",
                 "effect_allele.exposure", "other_allele.exposure", "effect_allele.outcome",
                 "other_allele.outcome", "eaf.outcome", "pval.outcome", "mr_keep")
  HARMUTMP <- cbind(as.data.table(dat)[, intersect(KEEP_COLS, names(dat)), with = FALSE],
                    data.table(outcome = nm_out, region = ex$region[1], gene_symbol = ex$gene_symbol[1]))
  HARMUTMP <- HARMUTMP[mr_keep == TRUE]
  HARMUTMP[, eaf.exposure := NA_real_]
  HARMUKB <<- rbind(HARMUKB, HARMUTMP)
  nsnp <- length(unique(dat$SNP))
  methods <- if (nsnp == 1) "mr_wald_ratio" else
    c("mr_ivw", "mr_weighted_median", if (nsnp >= 3) "mr_egger_regression")
  r <- tryCatch(mr(dat, method_list = methods), error = function(e) NULL)
  if (is.null(r) || nrow(r) == 0) return(NULL)
  r$nsnp_harm <- nsnp
  r
}

rows <- list()
for (o in odats) {  for (reg in unique(iv_rs$region)) {
    ex_r <- iv_rs[region == reg]
    for (g in unique(ex_r$ensg)) {
      ex <- ex_r[ensg == g]
      r <- tryCatch(mr_one(ex, o$dat, o$name), error = function(e) NULL)
      if (is.null(r)) next
      r$gene_symbol <- ex$gene_symbol[1]; r$ensg <- g; r$region <- reg
      r$outcome <- o$name
      rows[[length(rows) + 1]] <- r
    }
  }
  cat("done:", o$name, "\n")
}
res <- rbindlist(rows, fill = TRUE)
cat("结果行:", nrow(res), "\n")
if (nrow(HARMUKB)) fwrite(HARMUKB, file.path(res_dir, "harmonised_ukb_ldpruned.csv"))
if (nrow(res)) {
  out <- res[, .(gene_symbol, ensg, region, outcome, method, nsnp = nsnp_harm, b, se, pval)]
  out[, fdr := p.adjust(pval, "BH"), by = outcome]
  out[, fdr_family := .N, by = outcome]
  setorder(out, pval)
  fwrite(out, OUT_CSV)
  cat("\n=== UKB LD-pruned MR: SELENOT core regions ===\n")
  print(out[gene_symbol == "SELENOT" & region %in% c("Brain_Frontal_Cortex_BA9",
        "Brain_Cerebellum", "Brain_Cerebellar_Hemisphere"),
        .(outcome, region, method, nsnp, b = round(b, 4), se = round(se, 4),
          p = signif(pval, 3), fdr = signif(fdr, 3))][order(outcome, region)])
}
cat("=== DONE ===\n")
