# 29c_diag_attained.R — 诊断: SELENOT BA9 IV 在 GCST006699 (age at death) vs GCST006696 (attained age) 的 beta/EAF
suppressMessages({ library(data.table); library(TwoSampleMR) })
base <- "d:/code/bioinformatics/life/sl"; setwd(base)
iv <- fread("results/gtex_signif_iv_b37.csv")
ex <- iv[gene_symbol == "SELENOT" & region == "Brain_Frontal_Cortex_BA9"]
cat("IV 数:", nrow(ex), "\n")
k2r <- fread("results/iv_key2rsid.csv")
ex[, rsid := k2r$rsid[match(key37, k2r$key)]]
snps <- unique(ex$rsid[!is.na(ex$rsid)])

d99 <- as.data.table(extract_outcome_data(snps, "ebi-a-GCST006699", proxies = FALSE))
d96 <- as.data.table(extract_outcome_data(snps, "ebi-a-GCST006696", proxies = FALSE))
m <- merge(d99[, .(SNP, ea99 = effect_allele.outcome, oa99 = other_allele.outcome,
                   b99 = beta.outcome, eaf99 = eaf.outcome)],
           d96[, .(SNP, ea96 = effect_allele.outcome, oa96 = other_allele.outcome,
                   b96 = beta.outcome, eaf96 = eaf.outcome)], by = "SNP")
cat("\nEAF 缺失: 006699:", sum(is.na(m$eaf99)), " 006696:", sum(is.na(m$eaf96)), "\n")
cat("beta 相关(r):", cor(m$b99, m$b96, use = "complete.obs"), "\n")
cat("beta 反向相关(-r):", cor(m$b99, -m$b96, use = "complete.obs"), "\n")
cat("\n前 15 SNP 对照:\n")
print(head(m[, .(SNP, ea99, b99, eaf99, ea96, b96, eaf96)], 15))
cat("\nEA 不一致的 SNP 数:", sum(m$ea99 != m$ea96, na.rm = TRUE), "/", nrow(m), "\n")
