# 52_ldpruned_core_mr.R — 五期: GTEx IV LD 剪枝后重跑核心 MR（审稿 M2 修复）
# 背景: 三期 IV 直接用 GTEx v8 signif_variant_gene_pairs (q<0.05), 未 LD 剪枝,
#       IVW 在相关 IV 下反保守。本脚本按 gene×region 分组, 1000G EUR 本地 plink
#       r2 < 0.01, kb = 10000 剪枝, 再重跑核心三结局 MR。
# 暴露: results/gtex_signif_iv_b37.csv + rsid 缓存 results/iv_key2rsid.csv
# 结局 (全部本地, 不依赖 OpenGWAS):
#   A. GCST006699 母亲 age at death, n=246,941  (rsid join)
#   B. GCST008598 survival to 90th percentile    (chr:pos join)
#   C. Timmers lifegen 父母寿命 meta             (chr:pos join)
# 输出: results/gtex_signif_iv_b37_ldpruned.csv, results/mr_core_ldpruned.csv
# 措辞约束: MR 结论表述为"因果一致/方向一致/nominal", 不作"确证"
suppressMessages({
  library(data.table)
  library(ieugwasr)
  library(TwoSampleMR)
})
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
ref_dir <- file.path(base, "data/ref")
setwd(base)

IV_CSV   <- file.path(res_dir, "gtex_signif_iv_b37.csv")
RS_CSV   <- file.path(res_dir, "iv_key2rsid.csv")
IV_PRUN  <- file.path(res_dir, "gtex_signif_iv_b37_ldpruned.csv")
OUT_CSV  <- file.path(res_dir, "mr_core_ldpruned.csv")
FL_6699  <- file.path(ref_dir, "GCST006699_9547759.gz")
FL_8598  <- file.path(ref_dir, "GCST008598_Results_90th_percentile.txt.gz")
FL_TIM   <- file.path(ref_dir, "lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz")
PLINK    <- file.path(base, "tools", "plink", "plink.exe")
BFILE    <- file.path(base, "data", "ref", "1000G_Phase3_plinkfiles", "1000G_EUR_Phase3_plink")
stopifnot(file.exists(PLINK))

CLUMP_KB <- 10000
CLUMP_R2 <- 0.01

cat("=== 52_ldpruned_core_mr.R ===\n")
iv <- fread(IV_CSV)
k2r <- fread(RS_CSV)
iv[, rsid := k2r$rsid[match(key37, k2r$key)]]
iv_rs <- iv[!is.na(rsid) & rsid != ""]
iv_rs <- iv_rs[!duplicated(paste0(region, "_", gene_symbol, "_", rsid))]
cat("带 rsid IV:", nrow(iv_rs), "（", uniqueN(iv_rs$ensg), "基因 × ", uniqueN(iv_rs$region), "脑区）\n")

## 1. LD 剪枝 (per gene×region 分组, 1000G EUR 按染色体分面板, 本地 plink)
# 参考面板为 1000G.EUR.QC.{1..22} 分染色体 bfile, 按 IV 染色体逐 chr clump
iv_rs[, chr := sub(":.*$", "", key37)]
iv_rs[, grp := paste0(region, "_", gene_symbol)]
cdat_all <- iv_rs[, .(rsid, pval = pval_nominal, id = grp, chr)]
cdat_all <- cdat_all[!duplicated(paste0(id, "_", rsid))]
cat("LD 剪枝:", length(unique(cdat_all$id)), "组 /", nrow(cdat_all), "SNP ...\n")
pruned <- list()
for (ch in unique(cdat_all$chr)) {
  bfile_chr <- file.path(BFILE, paste0("1000G.EUR.QC.", ch))
  if (!file.exists(paste0(bfile_chr, ".bed"))) {
    cat("  跳过 chr", ch, ": 无 bfile\n"); next
  }
  r <- suppressWarnings(tryCatch(
    ld_clump(cdat_all[chr == ch, .(rsid, pval, id)], clump_kb = CLUMP_KB,
             clump_r2 = CLUMP_R2, clump_p = 1, plink_bin = PLINK, bfile = bfile_chr),
    error = function(e) { cat("  ld_clump chr", ch, "失败:", conditionMessage(e), "\n"); NULL }))
  if (!is.null(r)) pruned[[length(pruned) + 1]] <- as.data.table(r)
  cat("  chr", ch, "done:", if (is.null(r)) 0 else nrow(r), "/", nrow(cdat_all[chr == ch]), "\n")
}
pruned <- unique(rbindlist(pruned))
if (nrow(pruned) == 0) stop("LD 剪枝失败")
iv_pr <- iv_rs[grp %in% pruned$id]
iv_pr <- iv_pr[paste0(grp, "_", rsid) %in% paste0(pruned$id, "_", pruned$rsid)]
cat("剪枝后 IV:", nrow(iv_pr), "/", nrow(iv_rs), "（unique rsid:", uniqueN(iv_pr$rsid), "）\n")
iv_pr[, grp := NULL]
fwrite(iv_pr, IV_PRUN)

## 2. 结局 A: GCST006699 (母亲 age at death, rsid join)
cat("读取 GCST006699...\n")
o6699 <- fread(FL_6699, showProgress = FALSE,
               select = c("SNP", "ALLELE1", "ALLELE0", "A1FREQ", "BETA", "SE", "P_BOLT_LMM"))
o6699 <- o6699[SNP %in% iv_pr$rsid]
o6699 <- o6699[!duplicated(SNP)]
cat("GCST006699 覆盖 IV:", nrow(o6699), "\n")

## 3. 结局 B: GCST008598 (chr:pos join)
cat("读取 GCST008598...\n")
o8598all <- fread(FL_8598, showProgress = FALSE)
o8598all[, key := paste0(Chr, ":", Position)]
o8598 <- o8598all[key %in% iv_pr$key37]
o8598 <- o8598[!duplicated(key)]
rm(o8598all); invisible(gc())
cat("GCST008598 覆盖 IV:", nrow(o8598), "\n")

## 4. 结局 C: Timmers (chr:pos join)
cat("读取 Timmers...\n")
timall <- fread(FL_TIM, showProgress = FALSE,
                select = c("snpid", "chr", "pos", "a1", "a0", "n", "freq1", "beta1", "se", "p"))
timall[, key := paste0(chr, ":", pos)]
timall <- timall[!is.na(pos) & !is.na(beta1)]
timall <- timall[!duplicated(key)]
tim <- timall[key %in% iv_pr$key37]
rm(timall); invisible(gc())
cat("Timmers 覆盖 IV:", nrow(tim), "\n")

## 5. MR per (gene × region) per outcome
HARMCORE <- data.table()  # harmonised 明细 (SI 用)
mr_one <- function(ex, oc, join_col, label) {
  if (join_col == "rsid") {
    m <- match(ex$rsid, oc$SNP)
    o <- data.frame(
      SNP = ex$rsid,
      beta = oc$BETA[m], se = oc$SE[m],
      effect_allele = toupper(oc$ALLELE1[m]), other_allele = toupper(oc$ALLELE0[m]),
      eaf = oc$A1FREQ[m],
      Phenotype = label, id = label, stringsAsFactors = FALSE)
  } else {
    m <- match(ex$key37, oc$key)
    if (label == "survival_90th") {
      o <- data.frame(
        SNP = ex$variant_id,
        beta = oc$Beta[m], se = oc$SE[m],
        effect_allele = toupper(oc$EA[m]), other_allele = toupper(oc$NEA[m]),
        eaf = oc$EAF[m], samplesize = oc$Effective_N[m],
        Phenotype = label, id = label, stringsAsFactors = FALSE)
    } else {
      o <- data.frame(
        SNP = ex$variant_id,
        beta = oc$beta1[m], se = oc$se[m],
        effect_allele = toupper(oc$a1[m]), other_allele = toupper(oc$a0[m]),
        eaf = oc$freq1[m], samplesize = oc$n[m],
        Phenotype = label, id = label, stringsAsFactors = FALSE)
    }
  }
  keep <- !is.na(o$SNP) & !is.na(o$beta)
  o <- o[keep, ]
  if (nrow(o) == 0) return(NULL)
  o <- format_data(o, type = "outcome")
  e <- data.frame(
    SNP = if (join_col == "rsid") ex$rsid else ex$variant_id,
    beta = ex$slope, se = ex$slope_se,
    effect_allele = ex$alt, other_allele = ex$ref,
    pval = ex$pval_nominal, Phenotype = ex$gene_symbol,
    id = paste0(ex$region[1], "_", ex$ensg[1]), stringsAsFactors = FALSE)
  e <- format_data(e, type = "exposure", min_pval = 1e-300)
  dat <- tryCatch(harmonise_data(e, o, action = 2), error = function(e) NULL)
  if (is.null(dat) || nrow(dat) == 0) return(NULL)
  # 保存 harmonised 明细（第二轮审稿 SI 用, N2④）; 用列交集避免 exposure 无 EAF 时报错
  KEEP_COLS <- c("SNP", "beta.exposure", "se.exposure", "beta.outcome", "se.outcome",
                 "effect_allele.exposure", "other_allele.exposure", "effect_allele.outcome",
                 "other_allele.outcome", "eaf.outcome", "pval.outcome", "mr_keep")
  HARMUCORE_TMP <- cbind(as.data.table(dat)[, intersect(KEEP_COLS, names(dat)), with = FALSE],
                         data.table(outcome = label, region = ex$region[1], gene_symbol = ex$gene_symbol[1]))
  HARMUCORE_TMP <- HARMUCORE_TMP[mr_keep == TRUE]
  HARMUCORE_TMP[, eaf.exposure := NA_real_]  # exposure 端无 EAF 列, 补 NA
  HARMCORE <<- rbind(HARMCORE, HARMUCORE_TMP)
  nsnp <- length(unique(dat$SNP))
  methods <- if (nsnp == 1) "mr_wald_ratio" else
    c("mr_ivw", "mr_weighted_median", if (nsnp >= 3) "mr_egger_regression")
  r <- tryCatch(mr(dat, method_list = methods), error = function(e) NULL)
  if (is.null(r) || nrow(r) == 0) return(NULL)
  r$nsnp_harm <- nsnp
  r
}

specs <- list(
  list(oc = o6699, join = "rsid", label = "mothers_lifespan"),
  list(oc = o8598, join = "key37", label = "survival_90th"),
  list(oc = tim,   join = "key37", label = "timmers_lifespan"))
rows <- list()
for (sp in specs) {
  for (reg in unique(iv_pr$region)) {
    ex_r <- iv_pr[region == reg]
    for (g in unique(ex_r$ensg)) {
      ex <- ex_r[ensg == g]
      if (nrow(ex) == 0) next
      r <- tryCatch(mr_one(ex, sp$oc, sp$join, sp$label), error = function(e) NULL)
      if (is.null(r)) next
      r$gene_symbol <- ex$gene_symbol[1]; r$ensg <- g; r$region <- reg
      rows[[length(rows) + 1]] <- r
    }
  }
  cat("done:", sp$label, "\n")
}
res <- rbindlist(rows, fill = TRUE)
cat("结果行:", nrow(res), "\n")
if (nrow(HARMCORE)) fwrite(HARMCORE, file.path(dirname(OUT_CSV), "harmonised_core_ldpruned.csv"))
if (nrow(res)) {
  out <- res[, .(gene_symbol, ensg, region, outcome, method, nsnp = nsnp_harm, b, se, pval)]
  out[, fdr := p.adjust(pval, "BH"), by = outcome]
  out[, fdr_family := .N, by = outcome]
  setorder(out, pval)
  fwrite(out, OUT_CSV)
  cat("\n=== LD-pruned core MR top30 by p ===\n")
  print(head(out[, .(gene_symbol, region, outcome, method, nsnp,
                     b = round(b, 4), se = round(se, 4),
                     p = signif(pval, 3), fdr = signif(fdr, 3))], 30))
  cat("\n=== per-outcome family size (tests) ===\n")
  print(out[, .(family = fdr_family[1], n_sig_fdr05 = sum(fdr < 0.05)), by = outcome])
}
cat("=== DONE ===\n")
