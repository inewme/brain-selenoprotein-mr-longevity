# 12_coloc.R — 二期方向1: eQTL×长寿 GWAS 共定位 (coloc.abf)
# 暴露: eQTLGen SMR formatted besd --recode 提取 (cand7.raw, 7 候选基因 cis±1Mb)
#        eaf 来自 esi (eQTLGen AF), N = 31684 (eQTLGen 全血固定样本量)
# 结局: GCST008598 本地 (Deelen 2019 >90th 存活, n=11262/25483)
# 输出: results/coloc_longevity.csv (PP.H0..PP.H5)
suppressMessages({
  library(coloc); library(data.table)
})
base <- "d:/code/bioinformatics/life/sl"
res <- file.path(base, "results"); ref <- file.path(base, "data/ref")
besd_dir <- file.path(ref, "smr_besd")
N_EQTL <- 31684
cat("=== 12_coloc.R ===\n")

## 1. 暴露: cand30.raw
exp <- fread(file.path(res, "coloc_tmp", "cand30.raw"))
setnames(exp, c("ProbeID", "SNP", "Chr", "A1", "A2", "b", "SE", "p"))
exp[, p := ifelse(p <= 0 | is.na(p), 1e-300, p)]
cat("暴露 SNP 行:", nrow(exp), " 基因:", uniqueN(exp$ProbeID), "\n")

## 2. esi: rsid -> chr:pos + eaf  (323MB 文本流式)
esi_f <- file.path(besd_dir, "cis-eQTLs-full_eQTLGen_AF_incl_nr_formatted_20191212.new.txt_besd-dense.esi")
cat("读取 esi ...\n")
esi <- fread(esi_f, header = FALSE, showProgress = FALSE,
             col.names = c("chr", "rsid", "gd", "pos", "a1", "a2", "eaf"))
esi[, key := paste0(chr, ":", pos)]
cat("esi SNP:", nrow(esi), "\n")
saveRDS(esi[, .(rsid, key, eaf, a1, a2)], file.path(res, "esi_rsid_map.rds"))

## 3. 结局: GCST008598 (chr:pos 标识)
cat("读取 GCST008598 ...\n")
out_all <- fread(file.path(ref, "GCST008598_Results_90th_percentile.txt.gz"), showProgress = FALSE)
out_all[, key := paste0(Chr, ":", Position)]
cat("结局 SNP:", nrow(out_all), "\n")

## 4. 每基因 coloc
genes <- unique(exp$ProbeID)
rows <- list()
for (g in genes) {
  e <- exp[ProbeID == g]
  # join esi: eaf + chr:pos key
  e <- merge(e, esi[, .(rsid, key, eaf_e = eaf, a1_e = a1, a2_e = a2)],
             by.x = "SNP", by.y = "rsid", all.x = TRUE)
  miss <- sum(is.na(e$key)); if (miss) cat(g, " esi 缺失:", miss, "\n")
  e <- e[!is.na(key)]
  # join 结局 (chr:pos)
  o <- merge(e, out_all[, .(key, b_o = Beta, se_o = SE, p_o = `P-value`,
                            ea_o = EA, nea_o = NEA, eaf_o = EAF, n_o = Effective_N)],
             by = "key")
  o <- unique(o, by = "SNP")
  if (nrow(o) < 50) { cat(g, "重叠 SNP 不足:", nrow(o), "跳过\n"); next }
  # allele 对齐: 暴露 effect allele = A1; 结局 effect allele = ea_o
  keep0 <- toupper(o$ea_o) == toupper(o$A1) & toupper(o$nea_o) == toupper(o$A2)
  flip0 <- toupper(o$ea_o) == toupper(o$A2) & toupper(o$nea_o) == toupper(o$A1)
  o <- o[keep0 | flip0]
  o[, b_o := ifelse(toupper(ea_o) == toupper(A2) & toupper(nea_o) == toupper(A1),
                    -b_o, b_o)]
  o[, eaf_use := eaf_e]
  eaf_miss <- is.na(o$eaf_use)
  o$eaf_use[eaf_miss] <- o$eaf_o[eaf_miss]
  o <- o[!is.na(eaf_use) & eaf_use > 0 & eaf_use < 1]
  if (nrow(o) < 50) { cat(g, "对齐后 SNP 不足:", nrow(o), "跳过\n"); next }
  D1 <- list(snp = o$SNP, beta = o$b, varbeta = o$SE^2,
             pval = o$p, N = N_EQTL, MAF = pmin(o$eaf_use, 1 - o$eaf_use), type = "quant")
  D2 <- list(snp = o$SNP, beta = o$b_o, varbeta = o$se_o^2,
             pval = o$p_o, N = o$n_o, MAF = pmin(o$eaf_use, 1 - o$eaf_use), type = "quant")
  r <- tryCatch(coloc.abf(D1, D2), error = function(e) NULL)
  if (is.null(r)) next
  pp <- r$summary
  o[, zabs := abs(b / SE)]
  lead <- o[order(-zabs)][1]
  rows[[length(rows) + 1]] <- data.table(
    ensg = g, n_snp = nrow(o), lead_snp = lead$SNP,
    lead_eqtl_p = lead$p, lead_gwas_p = lead$p_o,
    PP.H0 = pp[["PP.H0.abf"]], PP.H1 = pp[["PP.H1.abf"]],
    PP.H2 = pp[["PP.H2.abf"]], PP.H3 = pp[["PP.H3.abf"]],
    PP.H4 = pp[["PP.H4.abf"]],
    nsnp_used = pp[["nsnps"]]
  )
  cat(sprintf("%s: n=%d PP.H4=%.3f PP.H3=%.3f\n", g, nrow(o),
              pp[["PP.H4.abf"]], pp[["PP.H3.abf"]]))
  invisible(gc())
}
res_dt <- rbindlist(rows, fill = TRUE)
gmap <- c(
  ENSG00000070961 = "ATP2B1", ENSG00000160145 = "KALRN", ENSG00000101460 = "MAP1LC3A",
  ENSG00000143226 = "FCGR2A", ENSG00000152495 = "CAMK4", ENSG00000101400 = "SNTA1",
  ENSG00000139180 = "NDUFA9", ENSG00000135404 = "CD63", ENSG00000048052 = "HDAC9",
  ENSG00000033627 = "ATP6V0A1", ENSG00000154822 = "PLCL2", ENSG00000145687 = "SSBP2",
  ENSG00000127334 = "DYRK2", ENSG00000198093 = "ZNF649", ENSG00000106484 = "MEST",
  ENSG00000163840 = "DTX3L", ENSG00000166669 = "ATF7IP2", ENSG00000142611 = "PRDM16",
  ENSG00000145390 = "USP53", ENSG00000129636 = "ITFG1", ENSG00000196576 = "PLXNB2",
  ENSG00000106477 = "CEP41", ENSG00000162852 = "CNST", ENSG00000117519 = "CNN3",
  ENSG00000177990 = "DPY19L2", ENSG00000113319 = "RASGRF2", ENSG00000141384 = "TAF4B",
  ENSG00000180530 = "NRIP1", ENSG00000050748 = "MAPK9", ENSG00000182568 = "SATB1"
)
res_dt[, gene := gmap[ensg]]
setorder(res_dt, -PP.H4)
fwrite(res_dt, file.path(res, "coloc_longevity.csv"))
cat("\n=== coloc PP.H4 排序 ===\n")
print(res_dt[, .(gene, n_snp, lead_snp, PP.H4, PP.H3)], digits = 3)
cat("=== DONE ===\n")