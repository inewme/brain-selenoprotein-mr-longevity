# 29d_anchor_snp.R — 用 APOE rs4420638 (G 等位 = 寿命缩短, 文献锚点) 校准 Pilling 系列数据集符号约定
suppressMessages({ library(data.table); library(TwoSampleMR) })
setwd("d:/code/bioinformatics/life/sl")
for (id in c("ebi-a-GCST006699", "ebi-a-GCST006696", "ebi-a-GCST006701", "ebi-a-GCST006700", "ebi-a-GCST006698")) {
  d <- tryCatch(as.data.table(extract_outcome_data("rs4420638", id, proxies = FALSE)), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0) { cat(id, ": 无数据\n"); next }
  cat(id, "| EA=", d$effect_allele.outcome[1], " OA=", d$other_allele.outcome[1],
      " beta=", d$beta.outcome[1], " se=", d$se.outcome[1],
      " eaf=", d$eaf.outcome[1],
      " -> (若 EA 为 G 且 beta<0 则该数据集编码与文献一致: G=缩短寿命)\n")
}
