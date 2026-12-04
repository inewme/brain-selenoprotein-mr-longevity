# 45_selenium_pqtl_ext_mr.R — 硒通路蛋白中介层扩展 (pQTL -> 寿命)
# 蛋白: TXN(x2), TXNRD1(decode 独立复制), SELENOW, SELENOS(x2), GPX1
# cis ±1Mb p<5e-8 (45a 过滤 + liftOver b37), 本地 1000G clump r2<0.01
# 结局: GCST008598 survival_90th (本地 b37 pos 对齐)
#       ebi-a-GCST006699 mothers_lifespan (OpenGWAS rsid 级)
# rsid 补齐: Western 自带 rs_id; 缺失者用 GCST008598 chr:pos->SNP 映射
# 输出: results/mr_selenium_pathway_ext.csv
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
cat("=== 45_selenium_pqtl_ext_mr.R ===\n")

scan_dir <- file.path(res_dir, "coloc_tmp", "pqtl_scan")
sig_files <- list.files(scan_dir, pattern = "_sig_b37\\.tsv$", full.names = TRUE)
cat("扫描文件:", length(sig_files), "\n")

iv_all <- rbindlist(lapply(sig_files, function(f) {
  d <- fread(f, colClasses = list(character = c("chr", "pos37", "pos38", "ea", "nea", "rs")))
  bn <- basename(f)
  prot <- sub("_.*", "", bn)
  src <- sub("_GCST\\d+.*", "", sub("^[^_]+_", "", bn))
  acc <- regmatches(bn, regexpr("GCST\\d+", bn))
  d[, protein := prot][, source := src][, accession := acc]
  d[, pos37n := as.numeric(pos37)]
  d[!is.na(pos37n) & !is.na(as.numeric(beta)) & as.numeric(se) > 0 &
    !is.na(as.numeric(p)) & as.numeric(p) < 5e-8 & !duplicated(paste0(chr, ":", pos37))]
}))
cat("显著 cis IV 行合计:", nrow(iv_all), "\n")
print(iv_all[, .(protein, source, nrow = .N), by = .(protein, source)])

## rsid 映射: GCST008598 chr:pos(b37) -> SNP
o8_idx <- fread(file.path(ref_dir, "GCST008598_Results_90th_percentile.txt.gz"),
                showProgress = FALSE, select = c("Chr", "Position", "SNP"))
setnames(o8_idx, c("chr", "pos", "SNP"))
o8_idx[, key := paste0(chr, ":", pos)]
k2rs <- o8_idx[, .(key, SNP)][!duplicated(key)]
iv_all[, key := paste0(chr, ":", pos37)]
iv_all[, rs := ifelse(is.na(rs) | rs == "" | rs == "NA", k2rs$SNP[match(key, k2rs$key)], rs)]
iv_rs <- iv_all[!is.na(rs) & rs != "" & rs != "." & rs != "NA"][!duplicated(paste0(protein, "_", source, "_", rs))]
cat("带 rsid IV:", nrow(iv_rs), "\n")
fwrite(iv_rs, file.path(res_dir, "selenium_iv_ext_clumped.csv"))

## per protein-source clump
iv_use <- rbindlist(lapply(split(iv_rs, paste0(iv_rs$protein, "_", iv_rs$source)), function(d) {
  chr <- d$chr[1]
  bfile <- file.path(bfile_dir, paste0("1000G.EUR.QC.", chr))
  out <- tryCatch({
    cl <- ld_clump_local(
      dat = as.data.frame(d[, .(rsid = rs, pval = as.numeric(p))]),
      bfile = bfile, plink_bin = plink_bin,
      clump_kb = 10000, clump_r2 = 0.01, clump_p = 5e-8)
    as.character(cl$rsid)
  }, error = function(e) {
    cat(d$protein[1], d$source[1], "clump 失败:", conditionMessage(e), "→ lead\n")
    d[order(as.numeric(p))][1]$rs
  })
  kept <- d[rs %in% out]
  cat(d$protein[1], "|", d$source[1], "clump:", nrow(kept), "/", nrow(d), "\n")
  kept
}), fill = TRUE)
cat("clump 后 IV:", nrow(iv_use), "\n")

## 结局 A: GCST008598 本地 (全列读一次复用)
o8 <- o8_idx
o8_full <- fread(file.path(ref_dir, "GCST008598_Results_90th_percentile.txt.gz"),
                 showProgress = FALSE,
                 select = c("SNP", "Chr", "Position", "EA", "NEA", "Beta", "SE", "P-value", "EAF", "Effective_N"))
setnames(o8_full, c("SNP", "chr", "pos", "EA", "NEA", "Beta", "SE", "P", "EAF", "Effective_N"))
o8_full[, key := paste0(chr, ":", pos)]

## 结局 B: GCST006699 本地 (rsid 或 chr:pos 混合格式, 用位置索引匹配)
o6 <- fread(file.path(ref_dir, "GCST006699_9547759.gz"), showProgress = FALSE,
            select = c("SNP", "CHR", "BP", "ALLELE1", "ALLELE0", "A1FREQ", "BETA", "SE", "P_BOLT_LMM"))
setnames(o6, c("SNP", "chr", "pos", "EA", "NEA", "EAF", "Beta", "SE", "P"))
o6 <- o6[!is.na(Beta) & !is.na(SE) & SE > 0 & !is.na(EAF)]
o6[, key := paste0(chr, ":", pos)]
o6 <- o6[!duplicated(key)]

mr_one_ext <- function(iv, odf, snp_map) {
  # snp_map: named vector key -> outcome SNP string
  e <- data.frame(
    SNP = unname(snp_map[iv$key]), beta = as.numeric(iv$beta), se = as.numeric(iv$se),
    effect_allele = toupper(as.character(iv$ea)), other_allele = toupper(as.character(iv$nea)),
    eaf = ifelse(is.na(as.numeric(iv$eaf)), 0.3, as.numeric(iv$eaf)),
    pval = as.numeric(iv$p),
    Phenotype = iv$protein[1], id = paste0(iv$protein[1], "_", iv$source[1]),
    stringsAsFactors = FALSE)
  e <- e[!is.na(e$SNP), ]
  if (nrow(e) == 0) return(NULL)
  e <- format_data(e, type = "exposure", min_pval = 1e-300)
  o <- format_data(as.data.frame(odf), type = "outcome")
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
for (combo in split(iv_use, paste0(iv_use$protein, "_", iv_use$source))) {
  iv <- combo
  # GCST008598 (key 对齐, SNP 名取自本地文件)
  oc <- o8_full[key %in% iv$key][!duplicated(key)]
  if (nrow(oc) > 0) {
    smap <- setNames(oc$SNP, oc$key)
    odf <- data.frame(SNP = oc$SNP, beta = oc$Beta, se = oc$SE,
                      effect_allele = toupper(oc$EA), other_allele = toupper(oc$NEA),
                      eaf = oc$EAF, samplesize = oc$Effective_N,
                      Phenotype = "survival_90th", id = "survival_90th",
                      stringsAsFactors = FALSE)
    r <- mr_one_ext(iv, odf, smap)
    if (!is.null(r)) {
      r$protein <- iv$protein[1]; r$source <- iv$source[1]; r$outcome <- "survival_90th"
      rows[[length(rows) + 1]] <- r
      cat(iv$protein[1], "|", iv$source[1], "| survival_90th nsnp=", r$nsnp_harm[1], "\n")
    } else cat(iv$protein[1], "|", iv$source[1], "| survival_90th harmonise 失败\n")
  }
  # GCST006699 (本地, key 对齐)
  oc6 <- o6[key %in% iv$key][!duplicated(key)]
  if (nrow(oc6) > 0) {
    smap6 <- setNames(oc6$SNP, oc6$key)
    odf6 <- data.frame(SNP = oc6$SNP, beta = oc6$Beta, se = oc6$SE,
                       effect_allele = toupper(oc6$EA), other_allele = toupper(oc6$NEA),
                       eaf = oc6$EAF, samplesize = 246941,
                       Phenotype = "mothers_lifespan", id = "mothers_lifespan",
                       stringsAsFactors = FALSE)
    r <- mr_one_ext(iv, odf6, smap6)
    if (!is.null(r)) {
      r$protein <- iv$protein[1]; r$source <- iv$source[1]; r$outcome <- "mothers_lifespan"
      rows[[length(rows) + 1]] <- r
      cat(iv$protein[1], "|", iv$source[1], "| mothers_lifespan nsnp=", r$nsnp_harm[1], "\n")
    } else cat(iv$protein[1], "|", iv$source[1], "| mothers_lifespan harmonise 失败\n")
  }
}
if (length(rows) == 0) stop("无可用 MR 结果")
res <- rbindlist(rows, fill = TRUE)
out <- res[, .(protein, source, outcome, method, nsnp = nsnp_harm, b, se, pval)]
out[, fdr := p.adjust(pval, "BH"), by = outcome]
setorder(out, outcome, pval)
fwrite(out, file.path(res_dir, "mr_selenium_pathway_ext.csv"))
cat("\n=== 硒通路蛋白扩展 MR ===\n")
print(out[, .(protein, source, outcome, method, nsnp,
              b = round(b, 4), se = round(se, 4),
              p = signif(pval, 3), fdr = signif(fdr, 3))])
cat("=== DONE ===\n")
