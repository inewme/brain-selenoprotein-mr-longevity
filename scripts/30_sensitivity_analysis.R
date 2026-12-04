# 30_sensitivity_analysis.R — 四期补充: 核心组合敏感性分析
# 组合: SELENOT (BA9/小脑/小脑半球) + NAAA (海马/黑质) + NDUFB3 (小脑) × 双结局
#   结局 A: GCST008598 survival_90th (本地)
#   结局 B: ebi-a-GCST006699 mothers_lifespan (OpenGWAS, rsid 级)
# 检验: IVW/WM/Egger + Cochran Q (mr_heterogeneity) + Egger 截距 (mr_pleiotropy_test)
#       + leave-one-out 最不稳定 SNP + MR-PRESSO (若已安装)
# 输出: results/mr_sensitivity.csv
suppressMessages({
  library(data.table)
  library(TwoSampleMR)
  library(ieugwasr)
})
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
ref_dir <- file.path(base, "data/ref")
setwd(base)

IV_CSV  <- file.path(res_dir, "gtex_signif_iv_b37.csv")
RS_CACHE <- file.path(res_dir, "iv_key2rsid.csv")
FL_OUT  <- file.path(ref_dir, "GCST008598_Results_90th_percentile.txt.gz")
OUT_CSV <- file.path(res_dir, "mr_sensitivity.csv")

COMBOS <- rbindlist(list(
  data.table(gene = "SELENOT", region = c("Brain_Frontal_Cortex_BA9", "Brain_Cerebellum", "Brain_Cerebellar_Hemisphere")),
  data.table(gene = "NAAA",    region = c("Brain_Hippocampus", "Brain_Substantia_nigra")),
  data.table(gene = "NDUFB3",  region = "Brain_Cerebellum")))
COMBOS[, combo_id := paste0(region, "_", gene)]

cat("=== 30_sensitivity_analysis.R ===\n")
presso_ok <- requireNamespace("MRPRESSO", quietly = TRUE)
cat("MRPRESSO 可用:", presso_ok, "\n")

iv <- fread(IV_CSV)
iv <- iv[paste0(region, "_", gene_symbol) %in% COMBOS$combo_id]
iv[, combo_id := paste0(region, "_", gene_symbol)]
cat("IV 行:", nrow(iv), "（组合:", uniqueN(iv$combo_id), "）\n")

## 1. 结局 A: GCST008598 本地
o8 <- fread(FL_OUT, showProgress = FALSE,
            select = c("Chr", "Position", "Beta", "SE", "EA", "NEA", "EAF", "Effective_N"))
o8[, key := paste0(Chr, ":", Position)]
o8 <- o8[key %in% iv$key37][!duplicated(key)]
cat("GCST008598 重叠:", nrow(o8), "\n")

## 2. rsid: 缓存优先 (29 号已建 iv_key2rsid.csv), 缺失 key 才查 API
k2r <- fread(RS_CACHE)
iv[, rsid := k2r$rsid[match(key37, k2r$key)]]
miss_keys <- setdiff(unique(iv$key37[is.na(iv$rsid)]), k2r$key)
if (length(miss_keys) > 0) {
  cat("缓存未覆盖 key:", length(miss_keys), "→ 查 API ...\n")
  chunks <- split(miss_keys, ceiling(seq_along(miss_keys) / 500))
  for (ck in chunks) {
    r <- tryCatch(variants_chrpos(ck), error = function(e) NULL)
    if (!is.null(r) && nrow(r) > 0) {
      r <- as.data.table(r)
      k2r <- rbind(k2r, r[, .(key = paste0(chr, ":", pos), rsid = name)])
    }
    Sys.sleep(2)
  }
  k2r <- unique(k2r[!is.na(rsid)])
  iv[, rsid := k2r$rsid[match(key37, k2r$key)]]
}
cat("rsid 命中:", sum(!is.na(iv$rsid)), "/", nrow(iv), "\n")

## 3. 结局 B: ebi-a-GCST006699（一次性提取全部需要的 rsid）
snps_all <- unique(iv$rsid[!is.na(iv$rsid)])
odat <- tryCatch(extract_outcome_data(snps = snps_all, outcomes = "ebi-a-GCST006699", proxies = FALSE),
                 error = function(e) NULL)
odat <- if (!is.null(odat)) as.data.table(odat) else NULL
cat("GCST006699 提取:", if (is.null(odat)) 0 else nrow(odat), "行\n")

build_ex <- function(ex) {
  data.frame(
    SNP = ex$variant_id, beta = ex$slope, se = ex$slope_se,
    effect_allele = ex$alt, other_allele = ex$ref,
    pval = ex$pval_nominal, Phenotype = ex$gene_symbol,
    id = ex$combo_id[1], stringsAsFactors = FALSE)
}
build_oc_local <- function(ex) {
  m <- match(ex$key37, o8$key)
  data.frame(
    SNP = ex$variant_id[m], beta = o8$Beta[m], se = o8$SE[m],
    effect_allele = toupper(o8$EA[m]), other_allele = toupper(o8$NEA[m]),
    eaf = o8$EAF[m], samplesize = o8$Effective_N[m],
    Phenotype = "survival_90th", id = "survival_90th", stringsAsFactors = FALSE)
}

run_sens <- function(dat, tag) {
  debug_once <<- !exists("dbg_done", envir = .GlobalEnv)
  if (debug_once) assign("dbg_done", TRUE, envir = .GlobalEnv)
  nsnp <- length(unique(dat$SNP))
  if (nsnp == 0) return(NULL)
  combo_info <- data.table(combo = tag, nsnp = nsnp,
                           Q_pval = NA_real_, Q_df = NA_integer_,
                           egger_int_pval = NA_real_,
                           loo_worst_snp = NA_character_,
                           loo_max_diff_b = NA_real_,
                           presso_global_p = NA_real_,
                           presso_outliers = NA_integer_,
                           presso_distortion_p = NA_real_)
  main <- tryCatch(mr(dat, method_list = c("mr_ivw", "mr_weighted_median",
                                           if (nsnp >= 3) "mr_egger_regression" else NULL)),
                   error = function(e) NULL)
  het <- tryCatch(as.data.table(mr_heterogeneity(dat)), error = function(e) NULL)
  if (!is.null(het) && nrow(het)) {
    if (debug_once) cat("  het 列:", paste(names(het), collapse = ","), "\n")
    h <- het[method == "MR IVW"]
    if (nrow(h)) { combo_info$Q_pval <- h$Q_pval[1]; combo_info$Q_df <- h$Q_df[1] }
  } else if (!is.null(het) && debug_once) cat("  het 空\n")
  ple <- tryCatch(mr_pleiotropy_test(dat), error = function(e) NULL)
  if (!is.null(ple) && nrow(ple)) combo_info$egger_int_pval <- ple$pval[1]
  loo <- tryCatch(as.data.table(mr_leaveoneout(dat)), error = function(e) NULL)
  ivw_b <- NA_real_
  if (!is.null(main) && nrow(main) > 0) {
    x <- main$b[main$method == "Inverse variance weighted"]
    if (length(x) > 0) ivw_b <- x[1]
  }
  if (!is.null(loo) && nrow(loo)) {
    worst <- loo[order(p)][1]
    combo_info$loo_worst_snp <- worst$SNP
    if (!is.na(ivw_b)) combo_info$loo_max_diff_b <- max(abs(loo$b - ivw_b), na.rm = TRUE)
  }
  if (presso_ok && nsnp >= 5) {
    pr <- tryCatch(MRPRESSO::mr_presso(
      BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
      SdOutcome = "se.outcome", SdExposure = "se.exposure",
      OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
      data = dat, NbDistribution = 1000, SignifThreshold = 0.05),
      error = function(e) { if (debug_once) cat("  PRESSO 错误:", conditionMessage(e), "\n"); NULL })
    if (!is.null(pr) && debug_once) cat("  PRESSO 结果结构:", paste(names(pr), collapse = ","), "\n")
    if (!is.null(pr)) {
      rt <- pr[["MR-PRESSO results"]]
      combo_info$presso_global_p <- rt[["Global Test"]]$Pvalue
      dt <- rt[["Distortion Test"]]
      outs <- dt[["Outliers Indices"]]
      combo_info$presso_outliers <- if (is.null(outs)) 0L else length(outs)
      combo_info$presso_distortion_p <- dt$Pvalue
    }
  }
  if (is.null(main) || nrow(main) == 0) return(combo_info)
  m <- as.data.table(main)[, .(method, b, se, pval)]
  out <- cbind(combo_info[rep(1, nrow(m))], m)
  out
}

rows <- list()
for (cid in COMBOS$combo_id) {
  ex <- iv[combo_id == cid]
  ## 结局 A
  oc <- build_oc_local(ex)
  oc <- oc[!is.na(oc$SNP), ]
  eA <- format_data(build_ex(ex), type = "exposure", min_pval = 1e-300)
  dat <- tryCatch(harmonise_data(eA, format_data(oc, type = "outcome"), action = 2),
                  error = function(e) { cat("  A harmonise 错误:", conditionMessage(e), "\n"); NULL })
  cat("  A dat:", if (is.null(dat)) "NULL" else nrow(dat), "\n")
  if (!is.null(dat) && nrow(dat)) {
    r <- run_sens(dat, paste0(cid, "|survival_90th"))
    if (!is.null(r)) rows[[length(rows) + 1]] <- r
  }
  ## 结局 B
  if (!is.null(odat)) {
    exr <- ex[!is.na(rsid)]
    exr <- exr[!duplicated(rsid)]
    od <- odat[SNP %in% exr$rsid]
    if (nrow(od)) {
      e2 <- data.frame(
        SNP = exr$rsid, beta = exr$slope, se = exr$slope_se,
        effect_allele = exr$alt, other_allele = exr$ref,
        pval = exr$pval_nominal, Phenotype = exr$gene_symbol,
        id = cid, stringsAsFactors = FALSE)
      e2 <- format_data(e2, type = "exposure", min_pval = 1e-300)
      dat2 <- tryCatch(harmonise_data(e2, data.frame(od), action = 2), error = function(e) NULL)
      if (!is.null(dat2) && nrow(dat2)) {
        r <- run_sens(dat2, paste0(cid, "|mothers_lifespan"))
        if (!is.null(r)) rows[[length(rows) + 1]] <- r
      }
    }
  }
  cat("done:", cid, "\n")
}
res <- rbindlist(rows, fill = TRUE)
cat("结果行:", nrow(res), " 列:", paste(names(res), collapse = ","), "\n")
if (nrow(res) && all(c("combo", "pval") %in% names(res))) setorder(res, combo, pval)
fwrite(res, OUT_CSV)
cat("\n=== 敏感性分析 ===\n")
print(res[, .(combo, nsnp, method, b = round(b, 4), se = round(se, 4),
              p = signif(pval, 3), Q_p = signif(Q_pval, 3), Egger_int_p = signif(egger_int_pval, 3),
              loo_diff_b = round(loo_max_diff_b, 4),
              presso_global_p = signif(presso_global_p, 3), presso_outliers)])
cat("=== DONE ===\n")
