# 42_two_step_mr.R — 两步 MR: SELENOT 脑表达 → 下游衰老相关表型
# 结局: OpenGWAS 定点探测（AD 主+次 / T2D / 认知 / 教育 / WMH / 空腹胰岛素 候选池, 取命中的）
# 输出: results/two_step_selenot_outcomes.csv
suppressMessages({ library(data.table); library(TwoSampleMR); library(ieugwasr) })
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
setwd(base)
cat("=== 42_two_step_mr.R ===\n")

REGIONS <- c("Brain_Frontal_Cortex_BA9", "Brain_Cerebellum")
iv <- fread(file.path(res_dir, "gtex_signif_iv_b37.csv"))
iv <- iv[gene_symbol == "SELENOT" & region %in% REGIONS]
RS_CSV <- file.path(res_dir, "iv_key2rsid.csv")
k2r <- if (file.exists(RS_CSV)) fread(RS_CSV) else {
  chunks <- split(unique(iv$key37), ceiling(seq_along(unique(iv$key37)) / 500)); k2 <- list()
  for (ck in chunks) { r <- tryCatch(variants_chrpos(ck), error = function(e) NULL)
    if (!is.null(r) && nrow(r) > 0) { r <- as.data.table(r); k2[[length(k2)+1]] <- r[, .(key = paste0(chr,":",pos), rsid = name)] } }
  k2r <- unique(rbindlist(k2, fill = TRUE)); fwrite(k2r, RS_CSV); k2r }
iv[, rsid := k2r$rsid[match(key37, k2r$key)]]
iv_rs <- iv[!is.na(rsid)][!duplicated(paste0(region, "_", rsid))]
cat("IV:", nrow(iv_rs), "\n")

## 候选结局池（已验证: AD 主/次 + G speed + BMI; 其余为探测）
## 注: ebi-a-GCST90029007 的实际 trait 是 BMI (n=532,396)，此前误标为 WMH，已按 harmonise 日志更正
CAND <- data.frame(
  target = c("alzheimer", "alzheimer_lambert", "t2d", "education", "cognition", "insulin", "bmi"),
  id = c("ebi-a-GCST90027158", "ieu-b-2", "ieu-a-26", "ieu-b-128", "ieu-a-1061",
         "ieu-b-21", "ebi-a-GCST90029007"),
  stringsAsFactors = FALSE)
chk <- tryCatch(gwasinfo(CAND$id), error = function(e) NULL)
cat("命中数据集:\n")
if (!is.null(chk) && nrow(chk) > 0) print(chk[, intersect(c("id","trait","year","sample_size","ncase","ncontrol"), names(chk))])
CAND <- CAND[CAND$id %in% (chk$id), ]
cat("纳入结局:", paste(CAND$target, CAND$id, sep = "=", collapse = "; "), "\n")

rows <- list()
for (k in seq_len(nrow(CAND))) {
  nm <- CAND$target[k]; oid <- CAND$id[k]
  od <- tryCatch(as.data.table(extract_outcome_data(snps = unique(iv_rs$rsid), outcomes = oid, proxies = FALSE)),
                 error = function(e) { cat("提取失败", nm, "\n"); NULL })
  if (is.null(od) || nrow(od) == 0) next
  for (reg in REGIONS) {
    ex <- iv_rs[region == reg]
    e <- data.frame(SNP = ex$rsid, beta = ex$slope, se = ex$slope_se,
                    effect_allele = ex$alt, other_allele = ex$ref, pval = ex$pval_nominal,
                    Phenotype = "SELENOT_brain", id = reg, stringsAsFactors = FALSE)
    e <- format_data(e, type = "exposure", min_pval = 1e-300)
    dat <- tryCatch(harmonise_data(e, data.frame(od), action = 2), error = function(e) NULL)
    if (is.null(dat) || nrow(dat) < 3) next
    nsnp <- length(unique(dat$SNP))
    r <- tryCatch(mr(dat, method_list = c("mr_ivw", "mr_weighted_median", "mr_egger_regression", "mr_weighted_mode")),
                  error = function(e) NULL)
    if (is.null(r) || nrow(r) == 0) next
    r$nsnp <- nsnp; r$region <- reg; r$oid <- oid; r$target <- nm
    rows[[length(rows) + 1]] <- r
  }
  Sys.sleep(2)
}
res <- rbindlist(rows, fill = TRUE)
if (nrow(res)) {
  out <- res[, .(target, oid, region, method, nsnp, b, se, pval)]
  out[, fdr := p.adjust(pval, "BH")]
  setorder(out, target, pval)
  fwrite(out, file.path(res_dir, "two_step_selenot_outcomes.csv"))
  cat("\n=== 两步 MR 结果 ===\n")
  print(out, digits = 3)
}
cat("=== DONE ===\n")
