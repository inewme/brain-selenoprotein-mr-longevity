# 69_s7_retry_phewas.R — S7 T2D/cognition 补行重试 (proxies=TRUE) + ieugwasr::phewas 全表型扫描
suppressMessages({ library(data.table); library(TwoSampleMR) })
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
setwd(base)

LEADS <- data.table(
  region = c("Brain_Frontal_Cortex_BA9", "Brain_Cerebellum", "Brain_Cerebellar_Hemisphere"),
  rsid   = c("rs113159855", "rs2049227", "rs10935815"))
iv <- fread(file.path(res_dir, "gtex_signif_iv_b37_ldpruned.csv"))
eqtl <- iv[gene_symbol == "SELENOT" & rsid %in% LEADS$rsid]
eqtl[, f_stat := (slope / slope_se)^2]
cat("phewas args:\n"); print(args(ieugwasr::phewas))

## 1. phewas 扫描 (3 leads, 全库)
r <- tryCatch(as.data.table(ieugwasr::phewas(variants = LEADS$rsid, pval = 1e-5)),
              error = function(e) { cat("phewas fail:", conditionMessage(e), "\n"); NULL })
if (!is.null(r) && nrow(r)) {
  fwrite(r, file.path(res_dir, "round6_lead_phewas_1e-5.csv"))
  cat("phewas (p<1e-5) 行数:", nrow(r), " 列:", paste(names(r), collapse = ", "), "\n")
  print(head(r[order(p)], 30))
} else cat("phewas 无结果或失败\n")

## 2. S7 补行重试
s7_path <- file.path(res_dir, "si_table_s7_phewas_pruned.csv")
s7 <- fread(s7_path)
PHE <- list(T2D = "ieu-a-26", cognition_small = "ieu-a-1061")
ph <- list()
for (nm in names(PHE)) {
  dd <- tryCatch(as.data.table(extract_outcome_data(LEADS$rsid, PHE[[nm]], proxies = TRUE)),
                 error = function(e) { cat("  fail:", nm, conditionMessage(e), "\n"); NULL })
  if (is.null(dd) || !nrow(dd)) { cat("  empty:", nm, "\n"); next }
  print(head(dd[, intersect(c("SNP", "proxy", "effect_allele.outcome", "other_allele.outcome",
                             "beta.outcome", "se.outcome", "pval.outcome", "eaf.outcome"), names(dd)), with = FALSE]))
  for (i in seq_len(nrow(dd))) {
    r2 <- LEADS$rsid[LEADS$rsid == dd$SNP[i]]
    if (!length(r2)) next
    e <- eqtl[rsid == r2]
    ph[[length(ph) + 1]] <- data.table(rsid = r2, region = e$region,
      outcome = nm, outcome_id = PHE[[nm]],
      ea = dd$effect_allele[i], beta_out = dd$beta.outcome[i], se_out = dd$se.outcome[i],
      p_out = dd$pval.outcome[i], eaf_out = dd$eaf.outcome[i], n_out = dd$n.outcome[i])
  }
}
if (length(ph)) {
  new <- rbindlist(ph, fill = TRUE)
  new <- merge(new, eqtl[, .(rsid, region, eqtl_alt = alt, eqtl_ref = ref, eqtl_slope = slope, f_stat)],
               by = c("rsid", "region"), all.x = TRUE)
  new[, flip := fifelse(ea == eqtl_ref, -1, 1)]
  new[, wald_b := flip * beta_out / eqtl_slope]
  new[, wald_se := se_out / abs(eqtl_slope)]
  new[, wald_p := 2 * pnorm(-abs(wald_b / wald_se))]
  coln <- names(s7)
  new <- new[, ..coln]
  s7 <- rbind(s7[!(outcome %in% names(PHE))], new)
  fwrite(s7, s7_path)
  cat("S7 补行:", nrow(new), " 总行:", nrow(s7), "\n")
  print(new[, .(rsid, outcome, wald_b = signif(wald_b, 3), wald_p = signif(wald_p, 3))])
} else cat("S7 补行仍失败\n")
cat("=== DONE 69 ===\n")
