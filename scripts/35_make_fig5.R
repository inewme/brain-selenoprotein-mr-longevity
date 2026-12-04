# 35_make_fig5.R — Fig 5: 证据分级矩阵 (gene × evidence line)
# 2026-12-02 重编码: MR 三行按 LD 剪枝主构型结果 (mr_core_ldpruned / mr_ukb_pilling_ldpruned)
# 2026-12-03 第六轮重编码: screen 修正后不提名任何候选 (整行 0); SELENOT brain coloc = uninformative (3);
#           ATP2B1 blood MR+coloc = partial (1)
# 2026-12-04 第七轮 (R4): single-cell 行整行改中性 'desc.' (编码 4), 不参与计分
suppressMessages({ library(data.table); library(ggplot2) })
base <- "d:/code/bioinformatics/life/sl"
fig_dir <- file.path(base, "manuscript", "figures")

# 证据线编码: 2 = significant, 1 = partial/nominal, 0 = none/not applicable,
#             3 = uninformative (层无法检验假设), -1 = conflict,
#             4 = descriptive (中性标记, 不参与 significant/partial 计分)
genes <- c("SELENOT", "NDUFB3", "NDUFA9", "KALRN", "FCGR2A", "SNTA1",
           "S100A8/9/12", "NAAA", "ATP2B1")
lines <- c("Transcriptomic aging sig.", "Genome-wide screen (corrected)", "Blood MR + coloc",
           "Brain MR (LD-pruned)", "Timmers replication (pruned)", "UKB 3-axis (pruned)",
           "Brain coloc", "Single-cell localization (descriptive)", "Expression–age (replicated)",
           "Plasma selenium pQTL (nominal)")

M <- matrix(c(
  #        SEL  NDB3 NDA9 KALN FCGR SNTA S100 NAAA ATP2
  c(        0,   0,   1,   2,   1,   1,   2,   0,   2),  # transcriptomic aging sig
  c(        0,   0,   0,   0,   0,   0,   0,   0,   0),  # corrected screen: 提名任何候选 (top=HLA 区)
  c(        0,   0,   2,   2,   1,   2,   0,   0,   1),  # blood MR + coloc (ATP2B1: MR 显著但 coloc 无信息 -> partial)
  c(        1,   0,   1,   0,   0,   0,   0,   1,   0),  # brain MR LD-pruned (SELENOT: BA9 nominal-protective; 剪枝后无 FDR 存活; U2: ATP2B1 无剪枝脑估计→none, 与 S3 一致)
  c(        1,   0,  -1,   0,   0,   0,   0,   1,   0),  # timmers pruned (SELENOT 三区保护 2 nominal; NDUFA9 方向混杂)
  c(        1,   1,   0,   0,   0,   0,   0,   0,   0),  # UKB pruned (SELENOT BA9 3/3 保护 2 nominal; NDUFB3 CB nominal)
  c(        3,   0,   1,   1,   0,  -1,   0,   0,   3),  # brain coloc (SELENOT: uninformative, 结局窗口无信号; ATP2B1 同类)
  c(        4,   4,   4,   4,   4,   4,   4,   4,   4),  # single-cell localization: 整行中性 'desc.', 不参与计分 (R4)
  c(        2,   0,   0,   0,   0,   0,   0,   0,   0),  # expression–age replicated (SELENOT: donor-level FDR 5.0e-5 + GSE11882 FDR 3.9e-8)
  c(        1,   0,   0,   0,   0,   0,   0,   0,   0)), # plasma selenium pQTL (nominal; SELENOT 为通路级 SELENOP/TXNRD1/GPX1 反向信号, 非 SELENOT 自身 pQTL)
  nrow = length(lines), byrow = TRUE)
dimnames(M) <- list(lines, genes)

df <- rbindlist(lapply(lines, function(l)
  data.table(line = l, gene = genes, v = M[l, ])))

lab <- c(`-1` = "conflict", `0` = "", `1` = "partial", `2` = "significant", `3` = "uninform.", `4` = "desc.")
df[, lab := lab[as.character(v)]]
df[, gene := factor(gene, levels = rev(genes))]
df[, line := factor(line, levels = rev(lines))]

pal <- c("-1" = "#C0392B", "0" = "grey95", "1" = "#F5CBA7", "2" = "#B7950B", "3" = "grey80", "4" = "#D6DBDF")
p <- ggplot(df, aes(x = gene, y = line, fill = as.character(v))) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = lab), size = 2.25,
            color = ifelse(df$v == 2, "white", "grey20")) +
  scale_fill_manual(values = pal, guide = "none") +
  coord_fixed() +
  labs(x = NULL, y = NULL, tag = "Fig 5",
       subtitle = paste0("Evidence-line matrix, six states:\n",
                         "conflict / none / partial / uninformative / significant / descriptive;\n",
                         "single-cell row neutral 'desc.' — not scored (SI Table S8)")) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 8.5),
        axis.text.y = element_text(size = 8.5),
        panel.grid = element_blank())
ggsave(file.path(fig_dir, "fig5_evidence_matrix.png"), p, width = 9.5, height = 5.6, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "fig5_evidence_matrix.pdf"), p, width = 9.5, height = 5.6)
cat("saved: fig5_evidence_matrix\n")
