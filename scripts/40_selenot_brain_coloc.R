# 40_selenot_brain_coloc.R — SELENOT 脑区 colocalization（项目联合证据门槛的自洽性检查）
# eQTL 端: eQTL Catalogue r7 17 脑数据集 (ge, liftOver b37, 全 cis 区统计)
# 结局端: GCST006699 母亲寿命 (本地 9547759.gz, BOLT 连续型)
#          GCST008598 90 百分位生存 (本地, cc 二分类)
#          Timmers lifegen combined Martingale (本地, 连续型)
# 输出: results/coloc_selenot_brain.csv
# 顺带输出: 结局 GWAS 在 SELENOT cis 窗口内的最小 p（反向因果检查）
suppressMessages({ library(coloc); library(data.table) })
base <- "d:/code/bioinformatics/life/sl"
res <- file.path(base, "results"); ref <- file.path(base, "data/ref")
cat("=== 40_selenot_brain_coloc.R ===\n")

eqtl_files <- list.files(file.path(res, "coloc_tmp", "eqtlcat"),
                         pattern = "^QTD\\d+_ENSG00000198843_b37\\.csv$", full.names = TRUE)
cat("eQTL 文件:", length(eqtl_files), "\n")
if (length(eqtl_files) == 0) stop("无 SELENOT b37 eQTL 文件，先跑 39b")

## 结局 1: GCST006699 母亲寿命（连续, b37, b37 pos）
cat("读取 GCST006699...\n")
o1 <- fread(file.path(ref, "GCST006699_9547759.gz"), showProgress = FALSE,
            select = c("SNP", "CHR", "BP", "ALLELE1", "ALLELE0", "A1FREQ", "BETA", "SE", "P_BOLT_LMM"))
setnames(o1, c("snp_o", "chr_o", "pos_o", "ea_o", "nea_o", "eaf_o", "b_o", "se_o", "p_o"))
o1[, N_o := 246941]
o1 <- o1[chr_o == 3 & pos_o >= 149000000 & pos_o <= 152200000]
o1 <- o1[!is.na(b_o) & !is.na(se_o) & !is.na(p_o) & !is.na(eaf_o) & se_o > 0]
o1[, key := paste0(3, ":", pos_o)]
o1 <- unique(o1, by = "key")
cat("GCST006699 窗口 SNP:", nrow(o1), " 最小p:", signif(min(o1$p_o), 3), "\n")

## 结局 2: GCST008598 90 百分位生存（二分类 cc, b37）
cat("读取 GCST008598...\n")
o2 <- fread(file.path(ref, "GCST008598_Results_90th_percentile.txt.gz"), showProgress = FALSE,
            select = c("Chr", "Position", "SNP", "EA", "NEA", "Beta", "SE", "P-value", "EAF", "Effective_N"))
setnames(o2, c("chr_o", "pos_o", "snp_o", "ea_o", "nea_o", "b_o", "se_o", "p_o", "eaf_o", "N_o"))
o2 <- o2[chr_o == 3 & pos_o >= 149000000 & pos_o <= 152200000]
o2 <- o2[!is.na(b_o) & !is.na(se_o) & !is.na(p_o) & !is.na(eaf_o) & se_o > 0]
o2[, key := paste0(3, ":", pos_o)]
o2 <- unique(o2, by = "key")
cat("GCST008598 窗口 SNP:", nrow(o2), " 最小p:", signif(min(o2$p_o), 3), "\n")
S_CC <- 11262 / (11262 + 25483)

## 结局 3: Timmers combined Martingale（连续, b37）
cat("读取 Timmers lifegen...\n")
o3 <- fread(file.path(ref, "lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz"), showProgress = FALSE,
            select = c("rsid", "chr", "pos", "a1", "a0", "n", "freq1", "beta1", "se", "p"))
setnames(o3, c("snp_o", "chr_o", "pos_o", "ea_o", "nea_o", "N_o", "eaf_o", "b_o", "se_o", "p_o"))
o3 <- o3[chr_o == 3 & pos_o >= 149000000 & pos_o <= 152200000]
o3 <- o3[!is.na(b_o) & !is.na(se_o) & !is.na(p_o) & !is.na(eaf_o) & se_o > 0]
o3[, key := paste0(3, ":", pos_o)]
o3 <- unique(o3, by = "key")
cat("Timmers 窗口 SNP:", nrow(o3), " 最小p:", signif(min(o3$p_o), 3), "\n")

OUTS <- list(
  list(id = "GCST006699_mothers_lifespan", dt = o1, type = "quant", s = NA_real_),
  list(id = "GCST008598_survival_90th",    dt = o2, type = "cc",    s = S_CC),
  list(id = "Timmers_combined_survival",   dt = o3, type = "quant", s = NA_real_)
)

rows <- list()
for (ff in eqtl_files) {
  qtd <- sub("_ENSG00000198843_b37\\.csv$", "", basename(ff))
  e <- tryCatch(fread(ff, showProgress = FALSE), error = function(e) NULL)
  if (is.null(e) || nrow(e) < 200) { cat("SKIP", qtd, "rows\n"); next }
  tissue <- e$tissue[1]; N_e <- e$N[1]
  e <- e[!is.na(beta) & !is.na(se) & !is.na(pvalue) & !is.na(maf) & se > 0 &
         is.finite(beta) & is.finite(se)]
  e[, key := paste0(chr, ":", pos)]
  e[, zabs := abs(beta / se)]
  e <- e[order(-zabs)][!duplicated(key)]
  cat(sprintf("%s | %s | eQTL SNP: %d\n", qtd, tissue, nrow(e)))
  for (oc in OUTS) {
    o <- merge(e[, .(key, ref, alt, beta, se, pvalue, maf)],
               oc$dt[, .(key, snp_o, ea_o, nea_o, b_o, se_o, p_o, eaf_o, N_o)], by = "key")
    keep0 <- toupper(o$ea_o) == toupper(o$alt) & toupper(o$nea_o) == toupper(o$ref)
    flip0 <- toupper(o$ea_o) == toupper(o$ref) & toupper(o$nea_o) == toupper(o$alt)
    o[flip0 == TRUE, b_o := -b_o]
    o <- o[keep0 | flip0]
    o[p_o <= 0, p_o := 1e-300]
    o[pvalue <= 0, pvalue := 1e-300]
    maf_use <- pmin(o$maf, 1 - o$maf)
    m <- is.na(maf_use); maf_use[m] <- pmin(o$eaf_o[m], 1 - o$eaf_o[m])
    o[, maf_u := maf_use]
    o <- o[!is.na(maf_u) & maf_u > 0 & maf_u < 1 & !is.na(N_o) & N_o > 0]
    if (nrow(o) < 200) { cat("  ", oc$id, "matched:", nrow(o), "skip\n"); next }
    D1 <- list(snp = o$snp_o, beta = o$beta, varbeta = o$se^2, pval = o$pvalue,
               N = N_e, MAF = o$maf_u, type = "quant")
    D2 <- if (oc$type == "cc") {
      list(snp = o$snp_o, beta = o$b_o, varbeta = o$se_o^2, pval = o$p_o,
           N = o$N_o, MAF = o$maf_u, s = oc$s, type = "cc")
    } else {
      list(snp = o$snp_o, beta = o$b_o, varbeta = o$se_o^2, pval = o$p_o,
           N = o$N_o, MAF = o$maf_u, type = "quant")
    }
    r <- tryCatch(coloc.abf(D1, D2), error = function(e) { cat("  coloc ERR:", conditionMessage(e), "\n"); NULL })
    if (!is.null(r)) {
      pp <- r$summary
      lead <- o[order(-abs(beta / se))][1]
      rows[[length(rows) + 1]] <- data.table(
        dataset = qtd, tissue = tissue, N_eqtl = N_e, outcome = oc$id,
        n_snp = nrow(o), lead_snp = lead$snp_o, lead_pos = lead$key,
        PP.H0 = pp[["PP.H0.abf"]], PP.H1 = pp[["PP.H1.abf"]], PP.H2 = pp[["PP.H2.abf"]],
        PP.H3 = pp[["PP.H3.abf"]], PP.H4 = pp[["PP.H4.abf"]])
    }
  }
}
rc <- rbindlist(rows, fill = TRUE)
setorder(rc, outcome, -PP.H4)
fwrite(rc, file.path(res, "coloc_selenot_brain.csv"))
cat("\n=== SELENOT 脑区 coloc top by outcome ===\n")
print(rc[, .(outcome, tissue, N_eqtl, n_snp, lead_snp, PP.H3, PP.H4)], digits = 3)
cat("=== DONE ===\n")
