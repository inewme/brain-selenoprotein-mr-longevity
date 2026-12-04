# 33_selenop_txnrd1_mr.R — 四期补充: 硒通路蛋白中介 MR (UKB-PPP SELENOP / TXNRD1 cis pQTL -> 寿命)
# 暴露: UKB-PPP (Sun 2023, Olink, n=47,745) 全基因组显著 cis pQTL, 本地 1000G clump
# 结局: GCST008598 survival_90th (本地 b37) + ebi-a-GCST006699 mothers_lifespan (rsid 级)
# 注: SELENOP=硒转运主蛋白(血浆硒状态标志), TXNRD1=硒依赖氧化还原酶 — 支撑 SELENOT 硒稳态机制链
# 输出: results/mr_selenium_pathway.csv
# 措辞约束: MR 结论表述为"因果一致/方向一致/nominal", 不作"确证"
suppressMessages({
  library(data.table)
  library(TwoSampleMR)
  library(ieugwasr)
})
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
ukbppp_dir <- file.path(res_dir, "coloc_tmp", "ukbppp")
bfile_dir <- file.path(base, "data/ref/1000G_Phase3_plinkfiles/1000G_EUR_Phase3_plink")
plink_bin <- file.path(base, "tools/plink/plink.exe")
setwd(base)

FL_OUT <- file.path(base, "data/ref", "GCST008598_Results_90th_percentile.txt.gz")
OUT_CSV <- file.path(res_dir, "mr_selenium_pathway.csv")

GENES <- data.table(
  gene = c("SELENOP", "TXNRD1"),
  gchr = c("5", "12"),
  gstart = c(42799982, 104609557),
  gend = c(42887494, 104744061))

cat("=== 33_selenop_txnrd1_mr.R ===\n")

## 1. 读显著 cis 变异
iv_all <- rbindlist(lapply(seq_len(nrow(GENES)), function(i) {
  g <- GENES$gene[i]
  f <- file.path(ukbppp_dir, paste0(g, "_sig.tsv"))
  if (!file.exists(f)) return(NULL)
  d <- fread(f)
  if (nrow(d) == 0) return(NULL)
  setnames(d, c("chromosome", "pos", "ea", "toa", "beta", "se", "eaf", "p", "rs", "iv_n"))
  d[, gene := g]
  d[, chromosome := as.character(chromosome)]
  d <- d[chromosome == GENES$gchr[i] & pos >= GENES$gstart[i] - 1e6 & pos <= GENES$gend[i] + 1e6]
  d[, key37 := paste0(chromosome, ":", pos)]
  d[!duplicated(key37)]
}))
cat("显著 cis IV 总行:", nrow(iv_all), "\n")
if (nrow(iv_all) == 0) stop("无显著 cis IV")
iv_all[, rs := ifelse(is.na(rs) | rs %in% c("NA", ""), NA_character_, rs)]
iv_rs <- iv_all[!is.na(rs)][!duplicated(paste0(gene, "_", rs))]

## 2. 本地 LD clump
iv_use <- rbindlist(lapply(unique(iv_rs$gene), function(g) {
  d <- iv_rs[gene == g]
  chr <- GENES[gene == g]$gchr
  bfile <- file.path(bfile_dir, paste0("1000G.EUR.QC.", chr))
  out <- tryCatch({
    cl <- ld_clump_local(
      dat = as.data.frame(d[, .(rsid = rs, pval = as.numeric(p))]),
      bfile = bfile, plink_bin = plink_bin,
      clump_kb = 10000, clump_r2 = 0.01, clump_p = 5e-8)
    as.character(cl$rsid)
  }, error = function(e) {
    cat(g, "本地 clump 失败:", conditionMessage(e), "→ 保留 lead SNP\n")
    d[order(as.numeric(p))][1]$rs
  })
  kept <- d[rs %in% out]
  cat(g, "clump:", nrow(kept), "/", nrow(d), "\n")
  kept
}))
cat("clump 后 IV 总行:", nrow(iv_use), "\n")
fwrite(iv_use, file.path(res_dir, "selenium_iv_clumped.csv"))

## 3. 结局 A: GCST008598 本地
o8 <- fread(FL_OUT, showProgress = FALSE)
o8[, key := paste0(Chr, ":", Position)]
o8 <- o8[key %in% iv_use$key37][!duplicated(key)]
cat("结局重叠 IV:", nrow(o8), "\n")

## 4. MR per protein
mr_one <- function(iv, oc, label) {
  e <- data.frame(
    SNP = as.character(iv$rs), beta = as.numeric(iv$beta), se = as.numeric(iv$se),
    effect_allele = as.character(iv$ea), other_allele = as.character(iv$toa),
    eaf = as.numeric(iv$eaf), pval = as.numeric(iv$p),
    Phenotype = iv$gene[1], id = iv$gene[1], stringsAsFactors = FALSE)
  e <- format_data(e, type = "exposure", min_pval = 1e-300)
  o <- data.frame(
    SNP = as.character(iv$rs[match(oc$key, iv$key37)]),
    beta = as.numeric(oc$Beta), se = as.numeric(oc$SE),
    effect_allele = toupper(as.character(oc$EA)),
    other_allele = toupper(as.character(oc$NEA)),
    eaf = as.numeric(oc$EAF), samplesize = as.numeric(oc$Effective_N),
    Phenotype = label, id = label, stringsAsFactors = FALSE)
  o <- o[!is.na(o$SNP), ]
  o <- format_data(o, type = "outcome")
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
for (g in unique(iv_use$gene)) {
  iv <- iv_use[gene == g]
  oc <- o8[key %in% iv$key37]
  if (nrow(oc) == 0) { cat(g, ": 无结局重叠\n"); next }
  r <- mr_one(iv, oc, "survival_90th")
  if (is.null(r)) { cat(g, ": MR 失败\n"); next }
  r$gene_symbol <- g; r$source <- "UKB-PPP_Sun2023"
  rows[[length(rows) + 1]] <- r
  cat("done:", g, "nsnp=", r$nsnp_harm[1], "\n")
}
res8 <- rbindlist(rows, fill = TRUE)
cat("GCST008598 线结果行:", nrow(res8), "\n")

## 5. 结局 B: ebi-a-GCST006699
odat <- tryCatch(extract_outcome_data(snps = unique(iv_use$rs),
                                      outcomes = "ebi-a-GCST006699", proxies = FALSE),
                 error = function(e) NULL)
res6 <- NULL
if (!is.null(odat) && nrow(odat) > 0) {
  odat <- as.data.table(odat)
  rows <- list()
  for (g in unique(iv_use$gene)) {
    iv <- iv_use[gene == g]
    od <- odat[SNP %in% iv$rs]
    if (nrow(od) == 0) next
    e <- data.frame(
      SNP = as.character(iv$rs), beta = as.numeric(iv$beta), se = as.numeric(iv$se),
      effect_allele = as.character(iv$ea), other_allele = as.character(iv$toa),
      eaf = as.numeric(iv$eaf), pval = as.numeric(iv$p),
      Phenotype = g, id = g, stringsAsFactors = FALSE)
    e <- format_data(e, type = "exposure", min_pval = 1e-300)
    od <- data.frame(od)
    dat <- tryCatch(harmonise_data(e, od, action = 2), error = function(e) NULL)
    if (is.null(dat) || nrow(dat) == 0) next
    nsnp <- length(unique(dat$SNP))
    methods <- if (nsnp == 1) "mr_wald_ratio" else
      c("mr_ivw", "mr_weighted_median", if (nsnp >= 3) "mr_egger_regression")
    r <- tryCatch(mr(dat, method_list = methods), error = function(e) NULL)
    if (is.null(r) || nrow(r) == 0) next
    r$nsnp_harm <- nsnp
    r$gene_symbol <- g; r$source <- "UKB-PPP_Sun2023"
    rows[[length(rows) + 1]] <- r
    cat("ebi-a done:", g, "nsnp=", nsnp, "\n")
  }
  res6 <- rbindlist(rows, fill = TRUE)
}
cat("ebi-a 线结果行:", nrow(res6), "\n")

## 6. 汇总
all_res <- rbind(
  res8[, .(gene_symbol, outcome = "survival_90th", method, nsnp = nsnp_harm, b, se, pval, source)],
  if (!is.null(res6)) res6[, .(gene_symbol, outcome = "mothers_lifespan", method, nsnp = nsnp_harm, b, se, pval, source)] else NULL,
  fill = TRUE)
all_res[, fdr := p.adjust(pval, "BH"), by = outcome]
setorder(all_res, pval)
fwrite(all_res, OUT_CSV)
cat("\n=== 硒通路蛋白 MR ===\n")
print(all_res[, .(gene_symbol, outcome, method, nsnp, b = round(b, 4), se = round(se, 4), p = signif(pval, 3), fdr = signif(fdr, 3))])
cat("=== DONE ===\n")
