# 13_gtex_brain_mr.R — 二期：GTEx 脑 eQTL 替换暴露（消除全血-脑组织错配）
#
# 暴露  : GTEx V8 independent eQTL（13 脑区，lead + 独立次级信号，GRCh38）
#         data/ref/GTEx_Analysis_v8_eQTL_independent/*.independent_eqtls.txt.gz
# 坐标  : rtracklayer::liftOver hg38ToHg19 -> GRCh37（结局端对齐）
# 结局  : GCST008598 本地（chr:pos b37 直接 join）+ ebi-a-GCST006699（OpenGWAS by rsid）
# 输出  : results/mr_gtex_brain.csv（gene × region × outcome）
#
# 措辞约束: MR 结论表述为"因果一致"，不作"确证"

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
gtex_dir <- file.path(ref_dir, "GTEx_Analysis_v8_eQTL_independent")
setwd(base)

CHAIN <- file.path(ref_dir, "hg38ToHg19.over.chain")  # 纯文本（gz 版 import.chain 读异常）
FL_OUT <- file.path(ref_dir, "GCST008598_Results_90th_percentile.txt.gz")
OUT_CSV <- file.path(res_dir, "mr_gtex_brain.csv")

BRAIN <- c("Brain_Amygdala", "Brain_Anterior_cingulate_cortex_BA24",
           "Brain_Caudate_basal_ganglia", "Brain_Cerebellar_Hemisphere",
           "Brain_Cerebellum", "Brain_Cortex", "Brain_Frontal_Cortex_BA9",
           "Brain_Hippocampus", "Brain_Hypothalamus",
           "Brain_Nucleus_accumbens_basal_ganglia", "Brain_Putamen_basal_ganglia",
           "Brain_Spinal_cord_cervical_c-1", "Brain_Substantia_nigra")

cat("=== 13_gtex_brain_mr.R ===\n")

## 1. 候选基因 A+B -> ENSG（GENCODE）
eg <- fread(file.path(res_dir, "evidence_grade.csv"))
cand <- eg[grade %in% c("A", "B")]
gtf <- fread(file.path(ref_dir, "gencode.v44.annotation.gtf.gz"),
             header = FALSE, skip = 3, sep = "\t", select = c(1, 4, 5, 3, 9),
             col.names = c("seqn", "start", "end", "type", "attr"), showProgress = FALSE)
gt <- gtf[type == "gene"]
s2e <- data.table(
  gene_symbol = sub('^.*gene_name "([^"]+)".*$', "\\1", gt$attr),
  ensg = sub("\\.[0-9]+$", "", sub('^.*gene_id "([^"]+)".*$', "\\1", gt$attr))
)
s2e <- unique(s2e)
rm(gt, gtf); invisible(gc())
cand_ensg <- s2e[gene_symbol %in% cand$gene_symbol]
cat("候选基因:", nrow(cand_ensg), "/", nrow(cand), "\n")

## 2. 读 13 脑区 independent eQTL -> 筛候选基因 IV
iv_list <- lapply(BRAIN, function(tis) {
  f <- file.path(gtex_dir, paste0(tis, ".v8.independent_eqtls.txt.gz"))
  d <- fread(f, showProgress = FALSE)
  d[, ensg := sub("\\.[0-9]+$", "", gene_id)]
  d <- d[ensg %in% cand_ensg$ensg]
  d[, region := tis]
  d
})
iv <- rbindlist(iv_list)
cat("脑区 IV 行:", nrow(iv), "（", uniqueN(iv$ensg), "基因 × ", uniqueN(iv$region), "脑区）\n")
if (nrow(iv) == 0) stop("无候选基因 IV")

## 3. 解析 variant_id（chr_pos_ref_alt_b38）-> GRanges -> liftOver -> b37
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
# 取每个输入的第一个映射（cumsum 索引法重建对应关系）
first_idx <- cumsum(elementNROWS(grl2)) - elementNROWS(grl2) + 1
gr_first <- unlist(grl2)[first_idx]
iv37[, chr37 := sub("^chr", "", as.character(seqnames(gr_first)))]
iv37[, pos37 := start(gr_first)]
iv37[, key37 := paste0(chr37, ":", pos37)]
iv37 <- iv37[!duplicated(key37)]
cat("liftOver 成功:", nrow(iv37), "/", nrow(iv), "（b37 chr:pos）\n")
# 落盘供复用
fwrite(iv37, file.path(res_dir, "gtex_iv_b37.csv"))

## 4. 结局 A：GCST008598 本地（b37 全读）
cat("读取 GCST008598...\n")
out_all <- fread(FL_OUT, showProgress = FALSE)
out_all[, key := paste0(Chr, ":", Position)]
o8 <- out_all[key %in% iv37$key37]
rm(out_all); invisible(gc())
cat("GCST008598 重叠 IV:", nrow(o8), "\n")
o8 <- o8[!duplicated(key)]

## 5. MR：gene × region × (GCST008598)
mr_one <- function(ex, oc, label) {
  # ex: 暴露行（GTEx），oc: 结局行（chr:pos 匹配表）
  # 旧列名 + format_data 自动加后缀（一期 05 验证过的用法）
  e <- data.frame(
    SNP = ex$variant_id, beta = ex$slope, se = ex$slope_se,
    effect_allele = ex$alt, other_allele = ex$ref,
    pval = ex$pval_nominal, Phenotype = ex$ensg, id = ex$iv_id,
    stringsAsFactors = FALSE)
  e <- format_data(e, type = "exposure", min_pval = 1e-300)
  o <- data.frame(
    # o8 端列名为 key（GCST chr:pos），与 ex$key37 同域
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
    c("mr_ivw", "mr_weighted_median",
      if (nsnp >= 3) "mr_egger_regression")
  r <- tryCatch(mr(dat, method_list = methods), error = function(e) NULL)
  if (is.null(r) || nrow(r) == 0) return(NULL)
  r$nsnp_harm <- nsnp
  r
}

iv37[, iv_id := paste0(region, "_", variant_id)]
iv37 <- iv37[!is.na(ensg)]
rows <- list()
reg_sets <- unique(iv37$region)
for (reg in reg_sets) {
  ex_r <- iv37[region == reg]
  for (g in unique(ex_r$ensg)) {
    ex <- ex_r[ensg == g]
    if (nrow(ex) == 0) next
    oc <- o8[key %in% ex$key37]
    if (nrow(oc) == 0) next
    gs <- cand_ensg$gene_symbol[match(g, cand_ensg$ensg)]
    r <- mr_one(ex, oc, "survival_90th")
    if (is.null(r)) next
    r$gene_symbol <- gs
    r$ensg <- g
    r$region <- reg
    r$z_l1 <- cand$z_l1[match(gs, cand$gene_symbol)]
    r$module <- cand$wgcna_module[match(gs, cand$gene_symbol)]
    rows[[length(rows) + 1]] <- r
  }
  cat("done:", reg, "\n")
}
res8 <- rbindlist(rows, fill = TRUE)
cat("GCST008598 线结果行:", nrow(res8), "\n")

## 6. 结局 B：ebi-a-GCST006699（rsid 反查 + extract_outcome_data）
cat("b37 chr:pos -> rsid（OpenGWAS API）...\n")
key2rsid <- NULL
chunks <- split(unique(iv37$key37), ceiling(seq_along(unique(iv37$key37)) / 500))
for (ch_i in chunks) {
  r <- tryCatch(variants_chrpos(ch_i), error = function(e) NULL)
  if (!is.null(r) && nrow(r) > 0) {
    r <- as.data.table(r)
    key2rsid <- rbind(key2rsid, r[, .(key = paste0(chr, ":", pos), rsid = name)])
  }
  Sys.sleep(1)
}
key2rsid <- unique(key2rsid)
cat("rsid 反查成功:", nrow(key2rsid), "/", length(unique(iv37$key37)), "\n")

iv37[, rsid := key2rsid$rsid[match(key37, key2rsid$key)]]
iv_rs <- iv37[!is.na(ensg)]
iv_rs <- iv_rs[!is.na(rsid) & !duplicated(rsid)]
cat("带 rsid IV:", nrow(iv_rs), "\n")

rows <- list()
if (nrow(iv_rs) > 0) {
  for (reg in reg_sets) {
    ex_r <- iv_rs[region == reg]
    if (nrow(ex_r) == 0) next
    odat <- tryCatch(extract_outcome_data(
      snps = ex_r$rsid, outcomes = "ebi-a-GCST006699", proxies = FALSE),
      error = function(e) NULL)
    if (is.null(odat) || nrow(odat) == 0) next
    odat <- as.data.table(odat)  # extract_outcome_data 返回 data.frame，转 dt 后才能用 [SNP %in% ...] 语法
    for (g in unique(ex_r$ensg)) {
      ex <- ex_r[ensg == g]
      if (nrow(ex) == 0) next
      gs <- cand_ensg$gene_symbol[match(g, cand_ensg$ensg)]
      e <- data.frame(
        SNP = ex$rsid, beta = ex$slope, se = ex$slope_se,
        effect_allele = ex$alt, other_allele = ex$ref,
        pval = ex$pval_nominal, Phenotype = gs, id = paste0(reg, "_", g),
        stringsAsFactors = FALSE)
      e <- format_data(e, type = "exposure", min_pval = 1e-300)
      od <- odat[SNP %in% ex$rsid]
      if (nrow(od) == 0) next
      od <- data.frame(od)  # extract_outcome_data 已是 outcome 格式，直接 harmonise
      dat <- tryCatch(harmonise_data(e, od, action = 2),
                      error = function(e) NULL)
      if (is.null(dat) || nrow(dat) == 0) next
      nsnp <- length(unique(dat$SNP))
      methods <- if (nsnp == 1) "mr_wald_ratio" else
        c("mr_ivw", "mr_weighted_median",
          if (nsnp >= 3) "mr_egger_regression")
      r <- tryCatch(mr(dat, method_list = methods), error = function(e) NULL)
      if (is.null(r) || nrow(r) == 0) next
      r$nsnp_harm <- nsnp
      r$gene_symbol <- gs; r$ensg <- g; r$region <- reg
      r$z_l1 <- cand$z_l1[match(gs, cand$gene_symbol)]
      r$module <- cand$wgcna_module[match(gs, cand$gene_symbol)]
      rows[[length(rows) + 1]] <- r
    }
    cat("ebi-a done:", reg, "\n")
    Sys.sleep(2)
  }
}
res6 <- rbindlist(rows, fill = TRUE)
cat("ebi-a 线结果行:", nrow(res6), "\n")

## 7. 汇总落盘
all_res <- rbind(res8[, .(gene_symbol, ensg, region, outcome = "survival_90th",
                          method, nsnp = nsnp_harm, b, se, pval, z_l1, module)],
                 res6[, .(gene_symbol, ensg, region, outcome = "mothers_lifespan",
                          method, nsnp = nsnp_harm, b, se, pval, z_l1, module)],
                 fill = TRUE)
all_res[, fdr := p.adjust(pval, "BH"), by = outcome]
setorder(all_res, pval)
fwrite(all_res, OUT_CSV)
cat("\n=== GTEx 脑 MR top20 by p ===\n")
print(head(all_res[, .(gene_symbol, region, outcome, method, nsnp, b, se, pval, fdr)], 20))
cat("=== DONE ===\n")
