# 21_brain_coloc.R — 三期方向 1: 三强基因脑组织 coloc 复验
# eQTL 端: eQTL Catalogue r7 (17 个脑数据集, ge, GRCh37, tabix 区域抓取, effect allele = ALT)
# 结局端: GCST008598 本地 (GRCh37)
# 输出: results/coloc_brain_3strong.csv
suppressMessages({ library(coloc); library(data.table) })
base <- "d:/code/bioinformatics/life/sl"
res <- file.path(base, "results"); ref <- file.path(base, "data/ref")
cat("=== 21_brain_coloc.R ===\n")

cat("读取 GCST008598 ...\n")
g <- fread(file.path(ref, "GCST008598_Results_90th_percentile.txt.gz"), showProgress = FALSE,
           select = c("Chr", "Position", "SNP", "EA", "NEA", "Beta", "SE", "P-value", "EAF", "Effective_N"))
setnames(g, c("chr", "pos", "snp_out", "ea_o", "nea_o", "b_o", "se_o", "p_o", "eaf_o", "n_o"))
g <- g[!is.na(b_o) & !is.na(se_o) & !is.na(p_o) & !is.na(ea_o) & se_o > 0]
g[, key := paste0(chr, ":", pos)]
g <- unique(g, by = "key")
cat("结局 SNP:", nrow(g), "\n")

genes <- c(KALRN = "ENSG00000160145", NDUFA9 = "ENSG00000139180", SNTA1 = "ENSG00000101400")
src <- file.path(res, "coloc_tmp", "eqtlcat")
files <- list.files(src, pattern = "^QTD\\d+_ENSG\\d+_b37\\.csv$", full.names = TRUE)
cat("抓取文件:", length(files), "\n")

rows_c <- list()
for (ff in files) {
  bi <- gsub("^QTD(\\d+)_ENSG.*$", "\\1", basename(ff))
  qtd <- paste0("QTD", bi)
  fn <- strsplit(basename(ff), "_")[[1]]
  gene_id <- fn[2]
  sym <- names(genes)[genes == gene_id]
  if (length(sym) == 0) sym <- gene_id
  tissue <- NA_character_
  e <- tryCatch(fread(ff, showProgress = FALSE), error = function(e) NULL)
  if (is.null(e) || nrow(e) < 50) { cat("SKIP", qtd, sym, "rows<50\n"); next }
  tissue <- e$tissue[1]; N_e <- e$N[1]
  e <- e[!is.na(beta) & !is.na(se) & !is.na(pvalue) & !is.na(maf) & se > 0 &
         is.finite(beta) & is.finite(se)]
  e[, key := paste0(chr, ":", pos)]
  # 去重: 同 key 多行取 beta 最显著 (不同 molecular_trait_object_id 情形)
  e[, zabs := abs(beta / se)]
  e <- e[order(-zabs)][!duplicated(key, by = "key")]
  o <- merge(e, g[, .(key, snp_out, ea_o, nea_o, b_o, se_o, p_o, eaf_o, n_o)], by = "key")
  # allele 对齐: eQTL effect = ALT; flip 结局至 eQTL 方向
  keep0 <- toupper(o$ea_o) == toupper(o$alt) & toupper(o$nea_o) == toupper(o$ref)
  flip0 <- toupper(o$ea_o) == toupper(o$ref) & toupper(o$nea_o) == toupper(o$alt)
  o[flip0 == TRUE, b_o := -b_o]
  o <- o[keep0 | flip0]
  o[p_o <= 0, p_o := 1e-300]
  o[pvalue <= 0, pvalue := 1e-300]
  maf_use <- pmin(o$maf, 1 - o$maf)
  m <- is.na(maf_use); maf_use[m] <- pmin(o$eaf_o[m], 1 - o$eaf_o[m])
  o[, maf_u := maf_use]
  o <- o[!is.na(maf_u) & maf_u > 0 & maf_u < 1 & !is.na(n_o) & n_o > 0]
  n_snp <- nrow(o)
  cat(sprintf("%s | %s: %d/%d SNP matched\n", sym, tissue, n_snp, nrow(e)))
  if (n_snp < 200) next
  D1 <- list(snp = o$snp_out, beta = o$beta, varbeta = o$se^2, pval = o$pvalue,
             N = N_e, MAF = o$maf_u, type = "quant")
  D2 <- list(snp = o$snp_out, beta = o$b_o, varbeta = o$se_o^2, pval = o$p_o,
             N = o$n_o, MAF = o$maf_u, type = "quant")
  r <- tryCatch(coloc.abf(D1, D2), error = function(e) { cat("  coloc ERROR:", conditionMessage(e), "\n"); NULL })
  if (!is.null(r)) {
    pp <- r$summary
    lead <- o[order(-abs(beta / se))][1]
    rows_c[[length(rows_c) + 1]] <- data.table(
      ensg = gene_id, gene = sym, dataset = qtd, tissue = tissue, N_eqtl = N_e,
      n_snp = n_snp, lead_snp = lead$rsid, lead_pos = lead$key,
      PP.H0 = pp[["PP.H0.abf"]], PP.H1 = pp[["PP.H1.abf"]], PP.H2 = pp[["PP.H2.abf"]],
      PP.H3 = pp[["PP.H3.abf"]], PP.H4 = pp[["PP.H4.abf"]])
  }
}
rc <- rbindlist(rows_c, fill = TRUE)
if (nrow(rc)) {
  setorder(rc, gene, -PP.H4)
  rc[, PP.H4.rank_in_gene := frank(-PP.H4), by = gene]
}
fwrite(rc, file.path(res, "coloc_brain_3strong.csv"))
cat("\n=== 脑组织 coloc 复验 (三强) ===\n")
print(rc[, .(gene, tissue, N_eqtl, n_snp, lead_snp, PP.H3, PP.H4)], digits = 3)
cat("=== DONE ===\n")
