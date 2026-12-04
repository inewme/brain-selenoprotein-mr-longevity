# 22_gtex_signif_mr.R — 三期: GTEx 脑 signif pairs MR（三强 + v4 新基因, 12 基因 × 13 脑区）
# 暴露: GTEx v8 signif_variant_gene_pairs（GRCh38, 全部显著 eQTL 变异）
# 坐标: rtracklayer::liftOver hg38ToHg19 -> GRCh37
# 结局: GCST008598 本地 + ebi-a-GCST006699（OpenGWAS rsid 级查询）
# 输出: results/mr_gtex_signif.csv
#
# 措辞约束: MR 结论表述为"因果一致/方向一致"，不作"确证"

suppressMessages({
  library(data.table)
  library(rtracklayer)
  library(GenomicRanges)
  library(TwoSampleMR)
  library(ieugwasr)
})

base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
ref_dir <- file.path(base, "data/ref")
gtex_dir <- file.path(ref_dir, "GTEx_v8_eQTL", "GTEx_Analysis_v8_eQTL")
setwd(base)

CHAIN <- file.path(ref_dir, "hg38ToHg19.over.chain")
FL_OUT <- file.path(ref_dir, "GCST008598_Results_90th_percentile.txt.gz")
OUT_CSV <- file.path(res_dir, "mr_gtex_signif.csv")

BRAIN <- c("Brain_Amygdala", "Brain_Anterior_cingulate_cortex_BA24",
           "Brain_Caudate_basal_ganglia", "Brain_Cerebellar_Hemisphere",
           "Brain_Cerebellum", "Brain_Cortex", "Brain_Frontal_Cortex_BA9",
           "Brain_Hippocampus", "Brain_Hypothalamus",
           "Brain_Nucleus_accumbens_basal_ganglia", "Brain_Putamen_basal_ganglia",
           "Brain_Spinal_cord_cervical_c-1", "Brain_Substantia_nigra")

GENES <- c(
  KALRN = "ENSG00000160145", NDUFA9 = "ENSG00000139180", SNTA1 = "ENSG00000101400",
  PPEF2 = "ENSG00000156194", NAAA = "ENSG00000138744", SELENOT = "ENSG00000198843",
  NDUFB3 = "ENSG00000119013", SOCS3 = "ENSG00000184557", S100A8 = "ENSG00000143546",
  S100A9 = "ENSG00000163220", S100A12 = "ENSG00000163221", ARF3 = "ENSG00000134287")

cat("=== 22_gtex_signif_mr.R ===\n")

## 1. 逐脑区读 signif pairs -> 筛 12 基因 IV
iv_list <- lapply(BRAIN, function(tis) {
  f <- file.path(gtex_dir, paste0(tis, ".v8.signif_variant_gene_pairs.txt.gz"))
  d <- fread(f, showProgress = FALSE, select = c("variant_id", "gene_id", "maf",
                                                 "pval_nominal", "slope", "slope_se"))
  d[, ensg := sub("\\.[0-9]+$", "", gene_id)]
  d <- d[ensg %in% GENES]
  d <- d[!duplicated(paste0(ensg, "_", variant_id))]
  d[, region := tis]
  d
})
iv <- rbindlist(iv_list)
iv[, gene_symbol := names(GENES)[match(ensg, GENES)]]
cat("脑区 IV 行:", nrow(iv), "（", uniqueN(iv$ensg), "基因 × ", uniqueN(iv$region), "脑区）\n")
if (nrow(iv) == 0) stop("无目标基因 IV")

## 2. liftOver b38 -> b37
v <- tstrsplit(iv$variant_id, "_")
stopifnot(v[[5]] == "b38")
iv[, chr38 := sub("^chr", "", v[[1]])]
iv[, pos38 := as.integer(v[[2]])]
iv[, ref := toupper(v[[3]])]
iv[, alt := toupper(v[[4]])]
gr <- GRanges(paste0("chr", iv$chr38), IRanges(iv$pos38, width = 1),
              strand = "*", seqinfo = Seqinfo(genome = "hg38"))
ch <- import.chain(CHAIN)
grl <- liftOver(gr, ch)
keep <- elementNROWS(grl) > 0
iv37 <- iv[keep, ]
grl2 <- grl[keep]
first_idx <- cumsum(elementNROWS(grl2)) - elementNROWS(grl2) + 1
gr_first <- unlist(grl2)[first_idx]
iv37[, chr37 := sub("^chr", "", as.character(seqnames(gr_first)))]
iv37[, pos37 := start(gr_first)]
iv37[, key37 := paste0(chr37, ":", pos37)]
iv37 <- iv37[!duplicated(paste0(region, "_", ensg, "_", key37))]
cat("liftOver 成功:", nrow(iv37), "/", nrow(iv), "\n")
fwrite(iv37, file.path(res_dir, "gtex_signif_iv_b37.csv"))

## 3. 结局 A: GCST008598 本地
cat("读取 GCST008598...\n")
out_all <- fread(FL_OUT, showProgress = FALSE)
out_all[, key := paste0(Chr, ":", Position)]
o8 <- out_all[key %in% iv37$key37]
rm(out_all); invisible(gc())
o8 <- o8[!duplicated(key)]
cat("GCST008598 重叠 IV:", nrow(o8), "\n")

## 4. MR per (gene × region): TwoSampleMR, Wald/IVW/weighted median/egger
mr_one <- function(ex, oc, label) {
  e <- data.frame(
    SNP = ex$variant_id, beta = ex$slope, se = ex$slope_se,
    effect_allele = ex$alt, other_allele = ex$ref,
    pval = ex$pval_nominal, Phenotype = ex$gene_symbol, id = ex$iv_id,
    stringsAsFactors = FALSE)
  e <- format_data(e, type = "exposure", min_pval = 1e-300)
  o <- data.frame(
    SNP = ex$variant_id[match(oc$key, ex$key37)],
    beta = oc$Beta, se = oc$SE,
    effect_allele = toupper(oc$EA), other_allele = toupper(oc$NEA),
    eaf = oc$EAF, samplesize = oc$Effective_N,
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

iv37[, iv_id := paste0(region, "_", variant_id)]
rows <- list()
for (reg in unique(iv37$region)) {
  ex_r <- iv37[region == reg]
  for (g in unique(ex_r$ensg)) {
    ex <- ex_r[ensg == g]
    if (nrow(ex) == 0) next
    oc <- o8[key %in% ex$key37]
    if (nrow(oc) == 0) next
    r <- mr_one(ex, oc, "survival_90th")
    if (is.null(r)) next
    r$gene_symbol <- ex$gene_symbol[1]
    r$ensg <- g
    r$region <- reg
    rows[[length(rows) + 1]] <- r
  }
  cat("done:", reg, "\n")
}
res8 <- rbindlist(rows, fill = TRUE)
cat("GCST008598 线结果行:", nrow(res8), "\n")

## 5. 结局 B: ebi-a-GCST006699（rsid 反查 OpenGWAS）
cat("b37 chr:pos -> rsid（OpenGWAS API, rsid 级查询）...\n")
key2rsid <- NULL
ukeys <- unique(iv37$key37)
chunks <- split(ukeys, ceiling(seq_along(ukeys) / 500))
for (ch_i in chunks) {
  r <- tryCatch(variants_chrpos(ch_i), error = function(e) NULL)
  if (!is.null(r) && nrow(r) > 0) {
    r <- as.data.table(r)
    key2rsid <- rbind(key2rsid, r[, .(key = paste0(chr, ":", pos), rsid = name)])
  }
  Sys.sleep(1)
}
if (is.null(key2rsid)) { key2rsid <- data.table(key = character(), rsid = character()) }
key2rsid <- unique(key2rsid)
cat("rsid 反查成功:", nrow(key2rsid), "/", length(ukeys), "\n")

iv37[, rsid := key2rsid$rsid[match(key37, key2rsid$key)]]
iv_rs <- iv37[!is.na(rsid)]
iv_rs <- iv_rs[!duplicated(paste0(region, "_", ensg, "_", rsid))]
cat("带 rsid IV:", nrow(iv_rs), "\n")

rows <- list()
if (nrow(iv_rs) > 0) {
  for (reg in unique(iv_rs$region)) {
    ex_r <- iv_rs[region == reg]
    if (nrow(ex_r) == 0) next
    odat <- tryCatch(extract_outcome_data(
      snps = unique(ex_r$rsid), outcomes = "ebi-a-GCST006699", proxies = FALSE),
      error = function(e) NULL)
    if (is.null(odat) || nrow(odat) == 0) { cat("ebi-a skip:", reg, "\n"); next }
    odat <- as.data.table(odat)
    for (g in unique(ex_r$ensg)) {
      ex <- ex_r[ensg == g]
      if (nrow(ex) == 0) next
      e <- data.frame(
        SNP = ex$rsid, beta = ex$slope, se = ex$slope_se,
        effect_allele = ex$alt, other_allele = ex$ref,
        pval = ex$pval_nominal, Phenotype = ex$gene_symbol,
        id = paste0(reg, "_", g), stringsAsFactors = FALSE)
      e <- format_data(e, type = "exposure", min_pval = 1e-300)
      od <- odat[SNP %in% ex$rsid]
      if (nrow(od) == 0) next
      od <- data.frame(od)
      dat <- tryCatch(harmonise_data(e, od, action = 2), error = function(e) NULL)
      if (is.null(dat) || nrow(dat) == 0) next
      nsnp <- length(unique(dat$SNP))
      methods <- if (nsnp == 1) "mr_wald_ratio" else
        c("mr_ivw", "mr_weighted_median", if (nsnp >= 3) "mr_egger_regression")
      r <- tryCatch(mr(dat, method_list = methods), error = function(e) NULL)
      if (is.null(r) || nrow(r) == 0) next
      r$nsnp_harm <- nsnp
      r$gene_symbol <- ex$gene_symbol[1]; r$ensg <- g; r$region <- reg
      rows[[length(rows) + 1]] <- r
    }
    cat("ebi-a done:", reg, "\n")
    Sys.sleep(2)
  }
}
res6 <- rbindlist(rows, fill = TRUE)
cat("ebi-a 线结果行:", nrow(res6), "\n")

## 6. 汇总
all_res <- rbind(
  res8[, .(gene_symbol, ensg, region, outcome = "survival_90th",
           method, nsnp = nsnp_harm, b, se, pval)],
  res6[, .(gene_symbol, ensg, region, outcome = "mothers_lifespan",
           method, nsnp = nsnp_harm, b, se, pval)],
  fill = TRUE)
all_res[, fdr := p.adjust(pval, "BH"), by = outcome]
setorder(all_res, pval)
fwrite(all_res, OUT_CSV)
cat("\n=== GTEx signif MR top25 by p ===\n")
print(head(all_res[, .(gene_symbol, region, outcome, method, nsnp, b, se, pval, fdr)], 25))
cat("=== DONE ===\n")
