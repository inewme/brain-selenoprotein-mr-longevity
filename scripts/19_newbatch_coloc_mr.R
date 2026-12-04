# 19_newbatch_coloc_mr.R — v4 新信号基因补批: coloc + Deelen MR
# 暴露: SMR besd recode (newbatch.raw) — b/SE; IV 集合 = eQTLGen significant 表该基因 SNP
# 结局: GCST008598 本地
# 输出: results/coloc_newbatch.csv + results/mr_newbatch.csv
suppressMessages({ library(coloc); library(data.table) })
base <- "d:/code/bioinformatics/life/sl"
res <- file.path(base, "results"); ref <- file.path(base, "data/ref")
N_EQTL <- 31684
cat("=== 19_newbatch_coloc_mr.R ===\n")

exp <- fread(file.path(res, "coloc_tmp", "newbatch.raw"))
setnames(exp, c("ProbeID", "SNP", "Chr", "A1", "A2", "b", "SE", "p"))
exp[, p := ifelse(p <= 0 | is.na(p), 1e-300, p)]
cat("暴露行:", nrow(exp), " 基因:", uniqueN(exp$ProbeID), "\n")

esi <- readRDS(file.path(res, "esi_rsid_map.rds"))

cat("读取 GCST008598 ...\n")
g <- fread(file.path(ref, "GCST008598_Results_90th_percentile.txt.gz"), showProgress = FALSE,
           select = c("Chr", "Position", "SNP", "EA", "NEA", "Beta", "SE", "P-value", "EAF", "Effective_N"))
setnames(g, c("chr", "pos", "snp_out", "ea_o", "nea_o", "b_o", "se_o", "p_o", "eaf_o", "n_o"))
g <- g[!is.na(b_o) & !is.na(se_o) & !is.na(p_o) & !is.na(ea_o) & se_o > 0]
g[, key := paste0(chr, ":", pos)]
cat("结局 SNP:", nrow(g), "\n")

cat("读取 eQTLGen significant 表 ...\n")
sig <- fread(file.path(ref, "eQTLGen_cis_full_20191211.txt.gz"), showProgress = FALSE,
             select = c("SNP", "Gene", "GeneSymbol", "Pvalue", "NrSamples"))
cat("significant 行:", nrow(sig), " 基因:", uniqueN(sig$Gene), "\n")

## coloc + MR 逐基因
gene_names <- c(ENSG00000156194 = "PPEF2", ENSG00000138744 = "NAAA",
  ENSG00000198843 = "SELENOT", ENSG00000119013 = "NDUFB3", ENSG00000184557 = "SOCS3",
  ENSG00000163221 = "S100A12", ENSG00000163220 = "S100A9", ENSG00000143546 = "S100A8",
  ENSG00000134287 = "ARF3")
rows_c <- list(); rows_m <- list()
for (gg in names(gene_names)) {
  sym <- gene_names[[gg]]
  e <- exp[ProbeID == gg]
  e <- merge(e, esi, by.x = "SNP", by.y = "rsid", all.x = TRUE)
  e <- e[!is.na(key) & !is.na(eaf)]
  o <- merge(e, g[, .(key, b_o, se_o, p_o, ea_o, nea_o, eaf_o, n_o)], by = "key")
  o <- unique(o, by = "SNP")
  o <- o[!is.na(b_o) & !is.na(se_o) & !is.na(p_o) & !is.na(b) & !is.na(SE) & !is.na(p) &
         !is.na(ea_o) & !is.na(nea_o) & !is.na(A1) & !is.na(A2) &
         !is.na(n_o) & !is.na(eaf_o) & n_o > 0 & se_o > 0 & SE > 0 &
         is.finite(b_o) & is.finite(se_o) & is.finite(b) & is.finite(SE)]
  o[p_o <= 0, p_o := 1e-300]
  # allele 对齐: 暴露 effect = A1
  keep0 <- toupper(o$ea_o) == toupper(o$A1) & toupper(o$nea_o) == toupper(o$A2)
  flip0 <- toupper(o$ea_o) == toupper(o$A2) & toupper(o$nea_o) == toupper(o$A1)
  o <- o[keep0 | flip0]
  o[, b_o := ifelse(toupper(ea_o) == toupper(A2) & toupper(nea_o) == toupper(A1), -b_o, b_o)]
  o[, eaf_use := eaf]
  m <- is.na(o$eaf_use); o$eaf_use[m] <- o$eaf_o[m]
  o <- o[!is.na(eaf_use) & eaf_use > 0 & eaf_use < 1]
  cat(sym, ":", nrow(o), "SNP\n")
  if (nrow(o) < 50) next

  ## coloc
  D1 <- list(snp = o$SNP, beta = o$b, varbeta = o$SE^2, pval = o$p,
             N = N_EQTL, MAF = pmin(o$eaf_use, 1 - o$eaf_use), type = "quant")
  D2 <- list(snp = o$SNP, beta = o$b_o, varbeta = o$se_o^2, pval = o$p_o,
             N = o$n_o, MAF = pmin(o$eaf_use, 1 - o$eaf_use), type = "quant")
  r <- tryCatch(coloc.abf(D1, D2), error = function(e) { cat("  coloc ERROR:", conditionMessage(e), "\n"); NULL })
  if (!is.null(r)) {
    pp <- r$summary
    o[, zabs := abs(b / SE)]; lead <- o[order(-zabs)][1]
    rows_c[[length(rows_c) + 1]] <- data.table(ensg = gg, gene = sym, n_snp = nrow(o),
      lead_snp = lead$SNP, PP.H0 = pp[["PP.H0.abf"]], PP.H1 = pp[["PP.H1.abf"]],
      PP.H2 = pp[["PP.H2.abf"]], PP.H3 = pp[["PP.H3.abf"]], PP.H4 = pp[["PP.H4.abf"]])
  }

  ## MR: IV = significant 表该基因 SNP ∩ recode
  iv <- sig[Gene == gg]$SNP
  iv <- iv[iv %in% o$SNP]
  if (length(iv) == 0) { cat("  IV=0\n"); next }
  d <- o[SNP %in% iv]
  d <- unique(d, by = "SNP")
  nsnp <- nrow(d)
  # 简易 IVW/Wald (结局 b_o/se_o 与暴露 b/SE 已对齐)
  if (nsnp == 1) {
    b <- d$b_o / d$b
    se <- sqrt((d$se_o)^2 / (d$b)^2)
    z <- b / se; p <- 2 * pnorm(-abs(z))
    rows_m[[length(rows_m) + 1]] <- data.table(gene = sym, method = "Wald ratio",
      nsnp = 1, b = b, se = se, p = p, iv_lead = d$SNP)
  } else {
    # IVW: Y ~ X through SNP ratios, weights = X var inverse
    bx <- d$b; by_ <- d$b_o
    vx <- d$SE^2; vy <- d$se_o^2
    ratio <- by_ / bx
    w <- 1 / (vy / bx^2 + by_^2 * vx / bx^4)
    b <- sum(w * ratio) / sum(w)
    se <- sqrt(1 / sum(w))
    z <- b / se; p <- 2 * pnorm(-abs(z))
    rows_m[[length(rows_m) + 1]] <- data.table(gene = sym, method = "IVW",
      nsnp = nsnp, b = b, se = se, p = p, iv_lead = d[order(-abs(b/SE))][1]$SNP)
  }
  cat(sprintf("  MR %s: nsnp=%d\n", sym, nsnp))
}
rc <- rbindlist(rows_c, fill = TRUE); rm_ <- rbindlist(rows_m, fill = TRUE)
if (nrow(rc)) { setorder(rc, -PP.H4); rc[, fdr_H4 := pmin(1, p.adjust(1 - PP.H4, "BH"))] }
if (nrow(rm_)) { rm_[, fdr := pmin(1, p.adjust(p, "BH"))]; setorder(rm_, p) }
fwrite(rc, file.path(res, "coloc_newbatch.csv"))
fwrite(rm_, file.path(res, "mr_newbatch.csv"))
cat("\n=== coloc 新批 ===\n"); print(rc, digits = 3)
cat("\n=== MR 新批 ===\n"); print(rm_, digits = 3)
cat("=== DONE ===\n")