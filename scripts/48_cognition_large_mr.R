# 48_cognition_large_mr.R — 大样本认知表现 GWAS 补测 (目标: Davies 2018, n≈300k)
# 复用 42_two_step_mr.R 逻辑: SELENOT BA9/小脑 IV -> OpenGWAS 大样本 cognitive performance
# 输出: results/two_step_cognition_large.csv, 并合入 results/two_step_selenot_outcomes.csv
suppressMessages({ library(data.table); library(TwoSampleMR); library(ieugwasr) })
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
setwd(base)
cat("=== 48_cognition_large_mr.R ===\n")

REGIONS <- c("Brain_Frontal_Cortex_BA9", "Brain_Cerebellum")
iv <- fread(file.path(res_dir, "gtex_signif_iv_b37.csv"))
iv <- iv[gene_symbol == "SELENOT" & region %in% REGIONS]
k2r <- fread(file.path(res_dir, "iv_key2rsid.csv"))
iv[, rsid := k2r$rsid[match(key37, k2r$key)]]
iv_rs <- iv[!is.na(rsid)][!duplicated(paste0(region, "_", rsid))]
cat("IV:", nrow(iv_rs), "\n")

## 1) 搜索大样本认知表现 GWAS ( Davies 2018 n≈300,486 优先 )
info <- tryCatch(gwasinfo(), error = function(e) NULL)
if (is.null(info)) stop("gwasinfo() failed — check OPENGWAS_JWT")
info <- as.data.table(info)
cand <- info[grepl("cognit|intelligence", info$trait, ignore.case = TRUE) &
             info$sample_size > 50000]
print(unique(cand[, intersect(c("id", "trait", "year", "sample_size"), names(cand))]))
sel <- cand[grepl("cognitive performance", cand$trait, ignore.case = TRUE)]
if (!nrow(sel)) sel <- cand
if (!any(sel$year == 2018)) {
  setorder(sel, -sample_size)
} else {
  sel <- rbind(sel[year == 2018], sel[year != 2018])
}
oid <- sel$id[1]; yr <- sel$year[1]; nm <- paste0("cognition_large_", yr)
cat("选择结局:", oid, "|", sel$trait[1], "| n =", sel$sample_size[1], "\n")

## 2) MR (与 42 相同流程)
rows <- list()
od <- tryCatch(as.data.table(extract_outcome_data(snps = unique(iv_rs$rsid), outcomes = oid, proxies = FALSE)),
               error = function(e) { cat("提取失败:", conditionMessage(e), "\n"); NULL })
if (is.null(od) || nrow(od) == 0) stop("outcome extraction empty")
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
res <- rbindlist(rows, fill = TRUE)
if (!nrow(res)) stop("no MR rows")
out <- res[, .(target, oid, region, method, nsnp, b, se, pval)]
out[, fdr := p.adjust(pval, "BH")]   # BH 在本结局内部
setorder(out, region, pval)
fwrite(out, file.path(res_dir, "two_step_cognition_large.csv"))
cat("\n=== 大样本认知补测结果 (FDR 在本结局内部) ===\n")
print(out, digits = 3)

## 3) 合入 two_step_selenot_outcomes.csv (旧行不动, 新行 FDR 为结局内 BH)
main_csv <- file.path(res_dir, "two_step_selenot_outcomes.csv")
old <- fread(main_csv)
if (!any(old$target == nm)) {
  fwrite(rbind(old, out, fill = TRUE), main_csv)
  cat("\n已合入", basename(main_csv), "新增", nrow(out), "行\n")
} else {
  cat("\n", nm, "已存在于主文件, 跳过合入\n")
}
cat("=== DONE ===\n")
