# 55_anchor_6697.R — 用 APOE 锚点 rs4420638 (G 等位 = 缩短寿命, 文献锚点) 实测
# ebi-a-GCST006697 (双亲合并 attained age) 的 beta 尺度编码:
#   若 EA=G 且 beta>0 → hazard 尺度 (负值=保护/寿命长)
#   若 EA=G 且 beta<0 → 年限/Martingale 尺度 (正值=保护)
# 对照: 6699 beta(G)=-0.029 (年限), 6696 +0.042 (hazard), 6701 +0.027 (hazard)
suppressMessages({ library(data.table); library(TwoSampleMR) })
setwd("d:/code/bioinformatics/life/sl")
for (id in c("ebi-a-GCST006697", "ebi-a-GCST006696", "ebi-a-GCST006701", "ebi-a-GCST006699")) {
  d <- tryCatch(as.data.table(extract_outcome_data("rs4420638", id, proxies = FALSE)), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0) { cat(id, ": 无数据\n"); next }
  cat(id, "| EA=", d$effect_allele.outcome[1], " OA=", d$other_allele.outcome[1],
      " beta=", d$beta.outcome[1], " se=", d$se.outcome[1], " eaf=", d$eaf.outcome[1], "\n")
}
cat("=== DONE ===\n")
