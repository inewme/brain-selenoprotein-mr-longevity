# 64_donor_composition_sensitivity.R — M8①: GTEx 供者水平聚合的区域组成敏感性分析
# (a) 供者脑区贡献分布 (每供者贡献的脑区数)
# (b) 敏感性 1: 仅完整贡献 13 脑区的供者子集, 重跑供者水平 limma
# (c) 敏感性 2: 全体供者, 模型加入区域贡献数 n_regions 作为组成协变量
# 输出: results/gtex_donor_region_composition.csv
#       results/gtex_selenium_age_donorlevel_sensitivity.csv
suppressMessages({ library(data.table); library(limma) })
base <- "d:/code/bioinformatics/life/sl"
d <- file.path(base, "data", "raw", "gtex_age")
res_dir <- file.path(base, "results")
cat("=== 64_donor_composition_sensitivity.R ===\n")

expr <- fread(file.path(d, "selenium_expression_gtex.tsv"))
pheno <- fread(file.path(d, "subject_phenotypes.txt"))
pheno[, AGE_mid := fcase(
  AGE == "20-29", 25, AGE == "30-39", 35, AGE == "40-49", 45,
  AGE == "50-59", 55, AGE == "60-69", 65,
  AGE == "70-79", 75, default = NA_real_)]
pheno[, subj := SUBJID]
expr[, subj := sub("^(GTEX-[^-]+)-.*$", "\\1", SAMPID)]
expr <- merge(expr, pheno[, .(subj, AGE_mid, SEX)], by = "subj", all.x = TRUE)
expr <- expr[!is.na(AGE_mid)]
br <- expr[tissue != "whole_blood"]
cat("脑区样本:", nrow(br), " 供者:", uniqueN(br$subj), " 组织:", uniqueN(br$tissue), "\n")

## (a) 供者区域贡献分布
# R3(第二轮审稿)更正历史: 旧版 n_samples = .N 是"供者×脑区×基因"行数 (硒通路 ~20 基因/样本),
# 恒等于 ~20×n_regions, 属合成列, 已按审稿意见删除; 现改为每供者真实脑区样本计数 uniqueN(SAMPID)
contrib <- br[, .(n_regions = uniqueN(tissue), n_samples = uniqueN(SAMPID)), by = subj]
cat("区域贡献分布:\n"); print(table(contrib$n_regions))
fwrite(contrib, file.path(res_dir, "gtex_donor_region_composition.csv"))

## 聚合 (与 58 同口径): 每供者每基因跨脑区均值
agg <- br[, .(tpm = mean(tpm), n_regions = uniqueN(tissue)), by = .(subj, gene_symbol, AGE_mid, SEX)]
wide0 <- dcast(agg, subj + AGE_mid + SEX + n_regions ~ gene_symbol, value.var = "tpm")
genes <- setdiff(names(wide0), c("subj", "AGE_mid", "SEX", "n_regions"))

run_limma <- function(wide, design_label, des) {
  m <- as.matrix(wide[, ..genes]); rownames(m) <- wide$subj
  class(m) <- "numeric"
  X <- log2(t(m) + 1)
  fit <- eBayes(lmFit(X, des))
  tt <- topTable(fit, coef = "AGE_mid", number = Inf, sort.by = "none")
  out <- data.table(gene_symbol = rownames(tt), beta_per_year = tt$logFC,
                    t_age = tt$t, p_age = tt$P.Value, p_bh = tt$adj.P.Val)
  out[, beta_per_decade := beta_per_year * 10]
  out[, n_donors := nrow(wide)]
  out[, design := design_label]
  out
}

## (b) 仅完整覆盖 13 脑区的供者
full_subj <- contrib[n_regions == 13]$subj
cat("完整 13 脑区供者:", length(full_subj), "\n")
wideF <- wide0[subj %in% full_subj]
pdF <- data.frame(AGE_mid = wideF$AGE_mid, sex = factor(ifelse(wideF$SEX == 1, "M", "F")))
desF <- model.matrix(~ AGE_mid + sex, data = pdF)
outF <- run_limma(wideF, "complete-coverage donors (13/13 regions), age+sex", desF)

## (c) 全体供者 + n_regions 协变量
pdA <- data.frame(AGE_mid = wide0$AGE_mid, sex = factor(ifelse(wide0$SEX == 1, "M", "F")),
                  n_regions = wide0$n_regions)
desA <- model.matrix(~ AGE_mid + sex + n_regions, data = pdA)
outA <- run_limma(wide0, "all donors, age+sex+n_regions (region-composition covariate)", desA)

out <- rbind(outF, outA)
setorder(out, design, p_age)
fwrite(out, file.path(res_dir, "gtex_selenium_age_donorlevel_sensitivity.csv"))

cat("\n=== SELENOT 关键行 ===\n")
print(out[gene_symbol == "SELENOT", .(design, n_donors, beta_per_decade = round(beta_per_decade, 4),
                                      t_age = round(t_age, 2), p_age = signif(p_age, 3), p_bh = signif(p_bh, 3))])
cat("\n=== 完整覆盖供者子集 top10 ===\n")
print(outF[1:10, .(gene_symbol, beta_per_decade = round(beta_per_decade, 4),
                   p_age = signif(p_age, 3), p_bh = signif(p_bh, 3))])
cat("\n=== n_regions 协变量模型 top10 ===\n")
print(outA[1:10, .(gene_symbol, beta_per_decade = round(beta_per_decade, 4),
                   p_age = signif(p_age, 3), p_bh = signif(p_bh, 3))])
cat("=== DONE ===\n")
