# 12b_coloc_retry.R — 补跑 coloc 缺失的 3 个基因 (FCGR2A/CEP41/SATB1)
suppressMessages({ library(coloc); library(data.table) })
base <- "d:/code/bioinformatics/life/sl"
res <- file.path(base, "results"); ref <- file.path(base, "data/ref")
N_EQTL <- 31684
TARGET <- c(ENSG00000143226 = "FCGR2A", ENSG00000106477 = "CEP41", ENSG00000182568 = "SATB1")

exp <- fread(file.path(res, "coloc_tmp", "cand30.raw"))
setnames(exp, c("ProbeID", "SNP", "Chr", "A1", "A2", "b", "SE", "p"))
exp[, p := ifelse(p <= 0 | is.na(p), 1e-300, p)]
exp <- exp[ProbeID %in% names(TARGET)]
cat("暴露行:", nrow(exp), "\n")

esi <- readRDS(file.path(res, "esi_rsid_map.rds"))
cat("esi 缓存:", nrow(esi), "\n")

cat("读取 GCST008598 ...\n")
out_all <- fread(file.path(ref, "GCST008598_Results_90th_percentile.txt.gz"), showProgress = FALSE)
out_all[, key := paste0(Chr, ":", Position)]

rows <- list()
for (g in names(TARGET)) {
  e <- exp[ProbeID == g]
  e <- merge(e, esi, by.x = "SNP", by.y = "rsid", all.x = TRUE)
  e <- e[!is.na(key)]
  o <- merge(e, out_all[, .(key, b_o = Beta, se_o = SE, p_o = `P-value`,
                            ea_o = EA, nea_o = NEA, eaf_o = EAF, n_o = Effective_N)],
             by = "key")
  o <- unique(o, by = "SNP")
  o <- o[!is.na(b_o) & !is.na(se_o) & !is.na(p_o) & !is.na(b) & !is.na(SE) & !is.na(p) &
         !is.na(ea_o) & !is.na(nea_o) & !is.na(A1) & !is.na(A2) &
         !is.na(n_o) & !is.na(eaf_o) & n_o > 0 &
         se_o > 0 & SE > 0 &
         is.finite(b_o) & is.finite(se_o) & is.finite(b) & is.finite(SE)]
  o[p_o <= 0 | is.na(p_o), p_o := 1e-300]
  o[p <= 0, p := 1e-300]
  cat(g, TARGET[[g]], "merge 后:", nrow(o), "\n")
  keep0 <- toupper(o$ea_o) == toupper(o$A1) & toupper(o$nea_o) == toupper(o$A2)
  flip0 <- toupper(o$ea_o) == toupper(o$A2) & toupper(o$nea_o) == toupper(o$A1)
  o <- o[keep0 | flip0]
  o[, b_o := ifelse(toupper(ea_o) == toupper(A2) & toupper(nea_o) == toupper(A1), -b_o, b_o)]
  o[, eaf_use := eaf]
  m <- is.na(o$eaf_use); o$eaf_use[m] <- o$eaf_o[m]
  o <- o[!is.na(eaf_use) & eaf_use > 0 & eaf_use < 1]
  cat("  对齐后:", nrow(o), "\n")
  if (nrow(o) < 50) next
  D1 <- list(snp = o$SNP, beta = o$b, varbeta = o$SE^2, pval = o$p,
             N = N_EQTL, MAF = pmin(o$eaf_use, 1 - o$eaf_use), type = "quant")
  D2 <- list(snp = o$SNP, beta = o$b_o, varbeta = o$se_o^2, pval = o$p_o,
             N = o$n_o, MAF = pmin(o$eaf_use, 1 - o$eaf_use), type = "quant")
  r <- tryCatch(coloc.abf(D1, D2), error = function(e) { cat("  ERROR:", conditionMessage(e), "\n"); NULL })
  if (is.null(r)) next
  pp <- r$summary
  o[, zabs := abs(b / SE)]; lead <- o[order(-zabs)][1]
  rows[[length(rows) + 1]] <- data.table(
    ensg = g, gene = TARGET[[g]], n_snp = nrow(o), lead_snp = lead$SNP,
    lead_eqtl_p = lead$p, lead_gwas_p = lead$p_o,
    PP.H0 = pp[["PP.H0.abf"]], PP.H1 = pp[["PP.H1.abf"]], PP.H2 = pp[["PP.H2.abf"]],
    PP.H3 = pp[["PP.H3.abf"]], PP.H4 = pp[["PP.H4.abf"]], nsnp_used = pp[["nsnps"]])
  cat(sprintf("  %s: n=%d PP.H4=%.3f\n", TARGET[[g]], nrow(o), pp[["PP.H4.abf"]]))
}
rd <- rbindlist(rows, fill = TRUE)
fwrite(rd, file.path(res, "coloc_retry.csv"))
# 并入主结果
main <- fread(file.path(res, "coloc_longevity.csv"))
m2 <- rbind(main[, .(ensg, gene, n_snp, lead_snp, PP.H4, PP.H3)], rd[, .(ensg, gene, n_snp, lead_snp, PP.H4, PP.H3)])
m2 <- unique(m2, by = "gene"); setorder(m2, -PP.H4)
fwrite(m2, file.path(res, "coloc_all_30.csv"))
print(m2, digits = 3)
cat("=== DONE ===\n")