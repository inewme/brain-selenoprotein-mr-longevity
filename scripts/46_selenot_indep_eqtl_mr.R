# 46_selenot_indep_eqtl_mr.R — SELENOT 独立 eQTL 资源 MR 复制 (第三个复制源)
# 暴露: eQTL Catalogue r7 独立脑数据集 (非 GTEx): Braineac2 putamen/SN, BrainSeq DLPFC, CommonMind DLPFC
#       p<5e-8 cis eQTL -> 本地 1000G chr3 clump r2<0.01
# rsid: 本地结局文件 SNP 列映射 (GCST006699 rsid 优先, GCST008598 位置名)
# 结局: GCST006699 mothers_lifespan (本地) + GCST008598 survival_90th (本地)
#       + Timmers combined (本地全统计, 串行读)
# 输出: results/mr_selenot_indep_eqtl.csv
suppressMessages({
  library(data.table)
  library(TwoSampleMR)
  library(ieugwasr)
})
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
ref_dir <- file.path(base, "data/ref")
bfile_dir <- file.path(base, "data/ref/1000G_Phase3_plinkfiles/1000G_EUR_Phase3_plink")
plink_bin <- file.path(base, "tools/plink/plink.exe")
setwd(base)
cat("=== 46_selenot_indep_eqtl_mr.R ===\n")

WIN_LO <- 149000000L; WIN_HI <- 152200000L
INDEP <- c("QTD000041", "QTD000046", "QTD000051", "QTD000075")

eqtl_files <- list.files(file.path(res_dir, "coloc_tmp", "eqtlcat"),
                         pattern = "^QTD\\d+_ENSG00000198843_b37\\.csv$", full.names = TRUE)
eqtl_files <- eqtl_files[substr(sapply(eqtl_files, basename), 1, 9) %in% INDEP]

iv_all <- rbindlist(lapply(eqtl_files, function(f) {
  d <- tryCatch(fread(f, showProgress = FALSE), error = function(e) NULL)
  if (is.null(d) || nrow(d) < 200) return(NULL)
  d <- d[!is.na(beta) & !is.na(se) & se > 0 & !is.na(pvalue) & !is.na(maf) &
         is.finite(beta) & is.finite(se)]
  d[, key := paste0(chr, ":", pos)]
  d <- d[pvalue < 5e-8 & pos >= WIN_LO & pos <= WIN_HI][!duplicated(key)]
  d[, dataset := sub("_ENSG00000198843_b37\\.csv$", "", basename(f))]
  cat(d$dataset[1], "显著 cis eQTL:", nrow(d), "\n")
  d
}), fill = TRUE)
if (nrow(iv_all) == 0) stop("无显著独立 eQTL")

## rsid 映射: GCST006699 (rsid) 优先
o6_idx <- fread(file.path(ref_dir, "GCST006699_9547759.gz"), showProgress = FALSE,
                select = c("SNP", "CHR", "BP"))
o6_idx[, key := paste0(CHR, ":", BP)]
m6 <- o6_idx[, .(key, SNP)][!duplicated(key)]
iv_all[, rs := m6$SNP[match(key, m6$key)]]
## fallback: GCST008598 索引
o8_idx <- fread(file.path(ref_dir, "GCST008598_Results_90th_percentile.txt.gz"),
                showProgress = FALSE, select = c("Chr", "Position", "SNP"))
setnames(o8_idx, c("chr", "pos", "SNP"))
o8_idx[, key := paste0(chr, ":", pos)]
m8 <- o8_idx[, .(key, SNP)][!duplicated(key)]
iv_all[, rs := ifelse(is.na(rs) | rs == "" | grepl("^\\d+:", rs), m8$SNP[match(key, m8$key)], rs)]
iv_all <- iv_all[!is.na(rs) & rs != "" & !grepl("^\\d+:", rs)][!duplicated(paste0(dataset, "_", rs))]
cat("带 rsid IV:", nrow(iv_all), "\n")

## per-dataset clump
iv_use <- rbindlist(lapply(split(iv_all, iv_all$dataset), function(d) {
  bfile <- file.path(bfile_dir, "1000G.EUR.QC.3")
  out <- tryCatch({
    cl <- ld_clump_local(
      dat = as.data.frame(d[, .(rsid = rs, pval = as.numeric(pvalue))]),
      bfile = bfile, plink_bin = plink_bin,
      clump_kb = 10000, clump_r2 = 0.01, clump_p = 5e-8)
    as.character(cl$rsid)
  }, error = function(e) {
    cat(d$dataset[1], "clump 失败:", conditionMessage(e), "→ lead\n")
    d[order(pvalue)][1]$rs
  })
  kept <- d[rs %in% out]
  cat(d$dataset[1], "clump:", nrow(kept), "/", nrow(d), "\n")
  kept
}), fill = TRUE)
cat("clump 后 IV:", nrow(iv_use), "\n")
fwrite(iv_use, file.path(res_dir, "selenot_indep_iv_clumped.csv"))

## 结局数据 (key 对齐)
build_oc <- function(idx, full_cols = NULL) idx
o6 <- fread(file.path(ref_dir, "GCST006699_9547759.gz"), showProgress = FALSE,
            select = c("SNP", "CHR", "BP", "ALLELE1", "ALLELE0", "A1FREQ", "BETA", "SE", "P_BOLT_LMM"))
setnames(o6, c("SNP", "chr", "pos", "EA", "NEA", "EAF", "Beta", "SE", "P"))
o6 <- o6[!is.na(Beta) & !is.na(SE) & SE > 0 & !is.na(EAF)]
o6[, key := paste0(chr, ":", pos)]
o6 <- o6[!duplicated(key)]

o8 <- o8_idx
o8_full <- fread(file.path(ref_dir, "GCST008598_Results_90th_percentile.txt.gz"),
                 showProgress = FALSE,
                 select = c("SNP", "Chr", "Position", "EA", "NEA", "Beta", "SE", "P-value", "EAF", "Effective_N"))
setnames(o8_full, c("SNP", "chr", "pos", "EA", "NEA", "Beta", "SE", "P", "EAF", "Effective_N"))
o8_full[, key := paste0(chr, ":", pos)]
o8_full <- o8_full[!duplicated(key)]

cat("读取 Timmers 全统计 (串行, 请等待)...\n")
oT <- fread(file.path(ref_dir, "lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz"),
            showProgress = FALSE,
            select = c("rsid", "chr", "pos", "a1", "a0", "n", "freq1", "beta1", "se", "p"))
oT <- oT[chr == 3 & pos >= WIN_LO & pos <= WIN_HI]
oT <- oT[!is.na(beta1) & !is.na(se) & se > 0 & !is.na(freq1) & !is.na(p)]
oT[, key := paste0(chr, ":", pos)]
oT <- oT[!duplicated(key)]
cat("Timmers 窗口行:", nrow(oT), "\n")

run_mr <- function(iv, odf, label) {
  smap <- setNames(odf$SNP, odf$key)
  e <- data.frame(
    SNP = unname(smap[iv$key]), beta = as.numeric(iv$beta), se = as.numeric(iv$se),
    effect_allele = toupper(as.character(iv$alt)), other_allele = toupper(as.character(iv$ref)),
    eaf = ifelse(is.na(as.numeric(iv$maf)), 0.3, pmin(as.numeric(iv$maf), 0.5)),
    pval = as.numeric(iv$pvalue),
    Phenotype = "SELENOT", id = iv$dataset[1], stringsAsFactors = FALSE)
  e <- e[!is.na(e$SNP), ]
  if (nrow(e) == 0) return(NULL)
  odf2 <- data.frame(
    SNP = odf$SNP,
    effect_allele = toupper(as.character(odf$EA)),
    other_allele = toupper(as.character(odf$NEA)),
    beta = as.numeric(odf$Beta), se = as.numeric(odf$SE),
    eaf = if (!is.null(odf$EAF) && !all(is.na(odf$EAF))) as.numeric(odf$EAF) else rep(0.3, nrow(odf)),
    samplesize = if (!is.null(odf$Effective_N)) as.numeric(odf$Effective_N)
                 else if (!is.null(odf$N)) as.numeric(odf$N) else rep(NA_real_, nrow(odf)),
    stringsAsFactors = FALSE)
  e <- format_data(e, type = "exposure", min_pval = 1e-300)
  o <- format_data(odf2, type = "outcome")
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

rows <- list()
for (ds in unique(iv_use$dataset)) {
  iv <- iv_use[dataset == ds]
  for (oc in list(
      list(label = "mothers_lifespan", d = o6),
      list(label = "survival_90th", d = o8_full),
      list(label = "timmers_combined", d = oT))) {
    oc_d <- oc$d[key %in% iv$key][!duplicated(key)]
    if (nrow(oc_d) == 0) { cat(ds, "|", oc$label, ": 无重叠\n"); next }
    r <- tryCatch(run_mr(iv, oc_d, oc$label), error = function(e) { cat(ds, oc$label, "ERR:", conditionMessage(e), "\n"); NULL })
    if (!is.null(r)) {
      r$dataset <- ds; r$outcome <- oc$label
      rows[[length(rows) + 1]] <- r
      cat(ds, "|", oc$label, "nsnp=", r$nsnp_harm[1], "\n")
    }
  }
}
if (length(rows) == 0) stop("无可用 MR 结果")
res <- rbindlist(rows, fill = TRUE)
out <- res[, .(dataset, outcome, method, nsnp = nsnp_harm, b, se, pval)]
out[, fdr := p.adjust(pval, "BH"), by = outcome]
setorder(out, outcome, dataset, pval)
fwrite(out, file.path(res_dir, "mr_selenot_indep_eqtl.csv"))
cat("\n=== 独立 eQTL 资源 SELENOT MR ===\n")
print(out[, .(dataset, outcome, method, nsnp,
              b = round(b, 4), se = round(se, 4),
              p = signif(pval, 3), fdr = signif(fdr, 3))])
cat("=== DONE ===\n")
