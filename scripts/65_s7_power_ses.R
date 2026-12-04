# 65_s7_power_ses.R — 第六轮: (1) S7 补 T2D/cognition_small 行; (2) M9 功率充足方向计数;
# (3) M4① modest SES/行为 trait 探针 (3 leads × 少量开放结局, 可用则用 phewas)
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

## ---------- 1. S7 补行 ----------
s7_path <- file.path(res_dir, "si_table_s7_phewas_pruned.csv")
s7 <- fread(s7_path)
cat("S7 现有 outcome:", paste(unique(s7$outcome), collapse = ", "), "\n")
PHE <- list(T2D = "ieu-a-26", cognition_small = "ieu-a-1061")
ph <- list()
for (nm in names(PHE)) {
  dd <- tryCatch(as.data.table(extract_outcome_data(LEADS$rsid, PHE[[nm]], proxies = FALSE)),
                 error = function(e) { cat("  fail:", nm, conditionMessage(e), "\n"); NULL })
  if (is.null(dd) || !nrow(dd)) next
  for (i in seq_len(nrow(dd))) {
    r <- LEADS$rsid[LEADS$rsid == dd$SNP[i]]
    if (!length(r)) next
    e <- eqtl[rsid == r]
    ph[[length(ph) + 1]] <- data.table(rsid = r, region = e$region,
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
} else cat("S7 补行失败 (API)\n")

## ---------- 2. M9 功率充足方向计数 ----------
mde <- fread(file.path(res_dir, "si_table_s6_mde.csv"))
core <- rbind(fread(file.path(res_dir, "mr_core_ldpruned.csv")),
              fread(file.path(res_dir, "mr_ukb_pilling_ldpruned.csv")), fill = TRUE)
cs <- core[gene_symbol == "SELENOT" & method == "Wald ratio"][, .(outcome, region, b, se, pval, fdr)]
d <- mde[cs, on = .(outcome, region), nomatch = 0L]
stopifnot(nrow(d) == 18)
protective_outcomes <- c("timmers_lifespan", "mothers_lifespan", "survival_90th")
d[, protective := fifelse(outcome %in% protective_outcomes, b > 0, b < 0)]
d[, ratio_mde_absb := mde_80 / abs(b)]
d[, informative := ratio_mde_absb < 1]
d[, nominal := pval < 0.05]
setorder(d, -protective, ratio_mde_absb)
cat("\n=== 18 轴方向 × 功率 ===\n")
print(d[, .(outcome, region, b = signif(b, 3), pval = signif(pval, 3),
            mde_80 = signif(mde_80, 3), ratio = signif(ratio_mde_absb, 3),
            protective, informative)], digits = 3)
cat("protective:", sum(d$protective), "/18; protective & informative(MDE<|b|):",
    sum(d$protective & d$informative),
    "; protective & ratio<1.1:", sum(d$protective & d$ratio_mde_absb < 1.1),
    "; protective & ratio<1.25:", sum(d$protective & d$ratio_mde_absb < 1.25),
    "; informative & nominal:", sum(d$informative & d$nominal), "\n")
fwrite(d, file.path(res_dir, "round6_power_informed_signcount.csv"))

## ---------- 3. M4① SES/行为探针 ----------
cat("\n=== ieugwasr exports ===\n")
print(grep("phewas|associations|variants", getNamespaceExports("ieugwasr"), value = TRUE))
outf <- file.path(res_dir, "round6_lead_ses_probe.csv")
done <- FALSE
if ("phewas" %in% getNamespaceExports("ieugwasr")) {
  r <- tryCatch(ieugwasr::phewas(id = LEADS$rsid, pval = 1),
                error = function(e) { cat("phewas fail:", conditionMessage(e), "\n"); NULL })
  if (!is.null(r)) {
    rr <- as.data.table(r)
    fwrite(rr, outf)
    cat("phewas 行数:", nrow(rr), " top nominal:\n")
    print(head(rr[order(p)][, .(id, rsid, trait, b, se, p, n)], 20))
    done <- TRUE
  }
}
if (!done) {
  SES <- list(education_years2016 = "ieu-a-1239", T2D = "ieu-a-26",
              cognition_small = "ieu-a-1061")
  rows <- list()
  for (nm in names(SES)) {
    dd <- tryCatch(as.data.table(extract_outcome_data(LEADS$rsid, SES[[nm]], proxies = FALSE)),
                   error = function(e) NULL)
    if (is.null(dd) || !nrow(dd)) next
    for (i in seq_len(nrow(dd))) {
      rows[[length(rows) + 1]] <- data.table(trait = nm, id = SES[[nm]], rsid = dd$SNP[i],
        ea = dd$effect_allele[i], beta = dd$beta.outcome[i], se = dd$se.outcome[i],
        p = dd$pval.outcome[i], n = dd$n.outcome[i])
    }
  }
  if (length(rows)) {
    rr <- rbindlist(rows, fill = TRUE)
    fwrite(rr, outf)
    print(rr[, .(trait, rsid, beta = signif(beta, 3), p = signif(p, 3))])
  } else cat("SES 探针 API 失败\n")
}
cat("=== DONE 65 ===\n")
