# 30b_diag_sens.R — 诊断: survival_90th 组合为何失败 / het 方法名 / PRESSO 报错
suppressMessages({ library(data.table); library(TwoSampleMR); library(MRPRESSO) })
base <- "d:/code/bioinformatics/life/sl"; setwd(base)
res_dir <- file.path(base, "results")
iv <- fread(file.path(res_dir, "gtex_signif_iv_b37.csv"))
iv <- iv[gene_symbol == "SELENOT" & region == "Brain_Frontal_Cortex_BA9"]
iv[, combo_id := paste0(region, "_", gene_symbol)]
k2r <- fread(file.path(res_dir, "iv_key2rsid.csv"))
iv[, rsid := k2r$rsid[match(key37, k2r$key)]]

o8 <- fread(file.path(base, "data/ref", "GCST008598_Results_90th_percentile.txt.gz"), showProgress = FALSE,
            select = c("Chr", "Position", "Beta", "SE", "EA", "NEA", "EAF", "Effective_N"))
o8[, key := paste0(Chr, ":", Position)]
oc <- o8[key %in% iv$key37][!duplicated(key)]
cat("o8 重叠:", nrow(oc), "\n")

e <- data.frame(SNP = iv$variant_id, beta = iv$slope, se = iv$slope_se,
                effect_allele = iv$alt, other_allele = iv$ref,
                pval = iv$pval_nominal, Phenotype = iv$gene_symbol,
                id = iv$combo_id[1], stringsAsFactors = FALSE)
e <- format_data(e, type = "exposure", min_pval = 1e-300)
o <- data.frame(SNP = iv$variant_id[match(oc$key, iv$key37)],
                beta = oc$Beta, se = oc$SE,
                effect_allele = toupper(oc$EA), other_allele = toupper(oc$NEA),
                eaf = oc$EAF, samplesize = oc$Effective_N,
                Phenotype = "survival_90th", id = "survival_90th", stringsAsFactors = FALSE)
o <- o[!is.na(o$SNP), ]
o <- format_data(o, type = "outcome")
cat("结局行:", nrow(o), "\n")
h <- tryCatch(harmonise_data(e, o, action = 2), error = function(e) { cat("harmonise 错误:", conditionMessage(e), "\n"); NULL })
cat("harmonise 行:", if (is.null(h)) "NULL" else nrow(h), "\n")
if (!is.null(h) && nrow(h)) {
  cat("nsnp:", length(unique(h$SNP)), "\n")
  het <- tryCatch(mr_heterogeneity(h), error = function(e) { cat("het 错误:", conditionMessage(e), "\n"); NULL })
  if (!is.null(het)) print(het[, c("method", "nsnp", "pval")])
  pr <- tryCatch(mr_presso(BetaOutcome = "beta_outcome", BetaExposure = "beta_exposure",
                           SdOutcome = "se_outcome", SdExposure = "se_exposure",
                           OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
                           data = h, NbDistribution = 200, SignifThreshold = 0.05),
                 error = function(e) { cat("PRESSO 错误:", conditionMessage(e), "\n"); NULL })
  if (!is.null(pr)) { cat("PRESSO OK, Global p:", pr$`MR-PRESSO results`$`Global Test`$Pvalue, "\n") }
}
