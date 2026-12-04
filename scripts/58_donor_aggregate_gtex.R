# 58_donor_aggregate_gtex.R — M7 修复: GTEx 表达~年龄的供者水平聚合分析
# 背景: 原 37 号分析样本水平 (2,642 samples/13 脑区), 供者跨区域重复进入 Stouffer。
# 本脚本按供者聚合 (每供者每基因取其全部脑区样本均值), 供者水平 limma (age+sex),
# 消除供者重复, 并输出实际 donor 数。与样本水平结果对比方向。
# 输出: results/gtex_selenium_age_donorlevel.csv
suppressMessages({ library(data.table); library(limma) })
base <- "d:/code/bioinformatics/life/sl"
d <- file.path(base, "data", "raw", "gtex_age")
res_dir <- file.path(base, "results")

expr <- fread(file.path(d, "selenium_expression_gtex.tsv"))
pheno <- fread(file.path(d, "subject_phenotypes.txt"))
pheno[, AGE_mid := fcase(
  AGE == "20-29", 25, AGE == "30-39", 35, AGE == "40-49", 45,
  AGE == "50-59", 55, AGE == "60-69", 65, AGE == "70-79", 75,
  default = NA_real_)]
pheno[, subj := SUBJID]
expr[, subj := sub("^(GTEX-[^-]+)-.*$", "\\1", SAMPID)]
expr[, subj := sub("^(GTEX-[^-]+)-.*$", "\\1", SAMPID)]
expr <- merge(expr, pheno[, .(subj, AGE_mid, SEX)], by = "subj", all.x = TRUE)
expr <- expr[!is.na(AGE_mid)]
# 仅脑区 (whole_blood 不聚合, 单区域无重复问题——供者=样本)
br <- expr[tissue != "whole_blood"]
cat("脑区样本:", nrow(br), " 供者:", uniqueN(br$subj), " 组织:", uniqueN(br$tissue), "\n")

# 供者水平聚合: 每供者每基因跨脑区均值
agg <- br[, .(tpm = mean(tpm)), by = .(subj, gene_symbol, AGE_mid, SEX)]
cat("聚合后 donor×gene 行:", nrow(agg), "\n")

wide <- dcast(agg, subj + AGE_mid + SEX ~ gene_symbol, value.var = "tpm")
genes <- setdiff(names(wide), c("subj", "AGE_mid", "SEX"))
m <- as.matrix(wide[, ..genes]); rownames(m) <- wide$subj
class(m) <- "numeric"
X <- log2(t(m) + 1)  # 20 基因 × 382 供者 (samples 在列)
pd <- data.frame(AGE_mid = wide$AGE_mid, sex = factor(ifelse(wide$SEX == 1, "M", "F")))
des <- model.matrix(~ AGE_mid + sex, data = pd)
fit <- eBayes(lmFit(X, des))
tt <- topTable(fit, coef = "AGE_mid", number = Inf, sort.by = "none")
out <- data.table(gene_symbol = rownames(tt), beta_per_year = tt$logFC,
                  t_age = tt$t, p_age = tt$P.Value, p_bh = tt$adj.P.Val)
out[, beta_per_decade := beta_per_year * 10]
out[, n_donors := nrow(wide)]
out[, design := "donor-level aggregate (13 brain regions mean per donor)"]
setorder(out, p_age)
fwrite(out, file.path(res_dir, "gtex_selenium_age_donorlevel.csv"))
cat("\n=== 供者水平聚合结果 (top12) ===\n")
print(head(out[, .(gene_symbol, beta_per_decade = round(beta_per_decade, 4),
                   t_age = round(t_age, 2), p_age = signif(p_age, 3), p_bh = signif(p_bh, 3))], 12))
cat("\n关键基因:\n")
print(out[gene_symbol %in% c("SELENOT", "SELENOW", "DIO2", "GPX4", "SELENOP"),
          .(gene_symbol, beta_per_decade = round(beta_per_decade, 4),
            t_age = round(t_age, 2), p_age = signif(p_age, 3), p_bh = signif(p_bh, 3))])
cat("=== DONE ===\n")
