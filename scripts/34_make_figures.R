# 34_make_figures.R — Aging Cell 投稿出版级图 (Fig 2/3/4)
# 数据: results/mr_gtex_signif.csv, mr_gtex_signif_timmers.csv, mr_ukb_pilling.csv,
#       mr_sensitivity.csv, hpa_celltype_localization.csv, mr_selenium_pathway.csv
# 输出: manuscript/figures/fig2_forest_selenot.{png,pdf} 等 (300 dpi)
# 措辞约束: 图注/标签使用 nominal / causal consistency, 不作"确证"
suppressMessages({
  library(data.table); library(ggplot2); library(patchwork)
})
base <- "d:/code/bioinformatics/life/sl"
fig_dir <- file.path(base, "manuscript", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

region_lab <- c(
  Brain_Frontal_Cortex_BA9 = "BA9 (frontal cortex)",
  Brain_Cerebellum = "Cerebellum",
  Brain_Cerebellar_Hemisphere = "Cerebellar hemisphere",
  Brain_Cerebellar_Hemisphere_L = "Cerebellar hemisphere")
method_lab <- c(
  "Inverse variance weighted" = "IVW",
  "Weighted median" = "Weighted median",
  "MR Egger" = "MR Egger",
  "Wald ratio" = "Wald ratio")

save_fig <- function(p, name, w, h) {
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h,
         dpi = 300, bg = "white")
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h)
  cat("saved:", name, "\n")
}

theme_pub <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92", color = NA),
        strip.text = element_text(face = "bold"),
        legend.title = element_text(size = 9), legend.text = element_text(size = 8))

## ---------- Fig 2: SELENOT 双队列脑 MR forest ----------
g3 <- rbind(
  fread(file.path(base, "results", "mr_gtex_signif.csv")),
  fread(file.path(base, "results", "mr_gtex_signif_timmers.csv")), fill = TRUE)
d2 <- g3[gene_symbol == "SELENOT" &
         outcome %in% c("mothers_lifespan", "timmers_lifespan") &
         region %in% names(region_lab) &
         method %in% c("Inverse variance weighted", "Weighted median", "MR Egger")]
d2[, cohort := fifelse(outcome == "mothers_lifespan",
                       "GCST006699\n(mother's age at death, n=246,941)",
                       "Timmers 2019\n(parental survival Cox, n=1,012,240)")]
d2[, meth := method_lab[method]]
d2[, reglab := factor(region_lab[region], levels = c("BA9 (frontal cortex)", "Cerebellum", "Cerebellar hemisphere"))]
d2 <- d2[order(region, factor(meth, c("IVW", "Weighted median", "MR Egger")))]
d2[, rowlab := meth]
p2 <- ggplot(d2, aes(x = b, y = rowlab, xmin = b - 1.96 * se, xmax = b + 1.96 * se,
                     color = cohort, shape = meth)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55") +
  geom_pointrange(size = 0.32, linewidth = 0.6, fatten = 2.2,
                  position = position_dodge(width = 0.55)) +
  facet_grid(reglab ~ cohort, scales = "free_y", space = "free_y") +
  scale_color_manual(values = c("#1F5FBF", "#C0392B")) +
  labs(x = expression(beta["SELENOT expression " %->% " longevity"] ~ " (95% CI)"),
       y = NULL, color = "Outcome cohort", shape = "MR method",
       tag = "Fig 2") +
  theme_pub +
  theme(axis.text.y = element_text(size = 8.5))
save_fig(p2, "fig2_forest_selenot", 9.5, 7.2)

## ---------- Fig 3: Pilling 三轴 + 敏感性 ----------
pl <- fread(file.path(base, "results", "mr_ukb_pilling.csv"))
d3 <- pl[gene_symbol %in% c("SELENOT", "NDUFB3") & method == "Inverse variance weighted" &
         region %in% names(region_lab)]
# 方向校准 (hazard 轴取负, 正 = 保护), 与报告 §12.1 判读一致
d3[, calibrated := fifelse(outcome %in% c("father_attained", "mother_attained"), -b, b)]
d3[, cal_se := se]
out_lab <- c(father_attained = "Father attained age (hazard, sign-flipped)",
             mother_attained = "Mother attained age (hazard, sign-flipped)",
             combined_attained = "Parents combined (Martingale)")
d3[, olang := out_lab[outcome]]
d3[, reglab := region_lab[region]]
d3[, lab := paste0(gene_symbol, " | ", reglab)]
d3 <- d3[order(outcome, factor(gene_symbol, c("SELENOT", "NDUFB3")), region)]
p3a <- ggplot(d3, aes(x = calibrated, y = reorder(lab, -as.numeric(factor(outcome))),
                      xmin = calibrated - 1.96 * cal_se, xmax = calibrated + 1.96 * cal_se,
                      color = gene_symbol)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55") +
  geom_pointrange(size = 0.30, linewidth = 0.55) +
  facet_grid(~ olang, scales = "free_x") +
  scale_color_manual(values = c(SELENOT = "#B7950B", NDUFB3 = "#1E8449")) +
  labs(x = expression(beta ~ "(calibrated: positive = longevity-protective, IVW 95% CI)"),
       y = NULL, color = "Gene", tag = "Fig 3a", subtitle = "Pilling 2017 UKB parental-attained-age axes (GTEx brain cis-eQTL IV)") +
  theme_pub + theme(axis.text.y = element_text(size = 7.6))

sens <- fread(file.path(base, "results", "mr_sensitivity.csv"))
sens_m <- sens[combo %like% "mothers_lifespan" & method == "Inverse variance weighted"]
sens_m[, combo_lab := gsub("\\|mothers_lifespan", "", combo)]
sens_m[, combo_lab := gsub("Brain_", "", combo_lab)]
sens_m[, combo_lab := gsub("_", " ", combo_lab)]
info <- sens_m[, .(combo_lab,
                   egger_int_pval = suppressWarnings(as.numeric(egger_int_pval)),
                   loo_max_diff_b = suppressWarnings(as.numeric(loo_max_diff_b)),
                   presso_global_p = suppressWarnings(as.numeric(presso_global_p)),
                   b = as.numeric(b), se = as.numeric(se))]
info[, lab := combo_lab]
info <- info[order(-egger_int_pval)]
p3b <- ggplot(info, aes(x = b, y = reorder(lab, egger_int_pval),
                        xmin = b - 1.96 * se, xmax = b + 1.96 * se)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55") +
  geom_pointrange(color = "#1F5FBF", size = 0.30, linewidth = 0.55) +
  geom_text(aes(label = paste0("Egger int p = ", signif(egger_int_pval, 2),
                               " | PRESSO global p = ", signif(presso_global_p, 2),
                               " | LOO max db = ", signif(loo_max_diff_b, 2))),
            x = Inf, hjust = 1.02, size = 2.6, color = "grey25", vjust = -1.0) +
  labs(x = expression(beta["IVW"] ~ " (95% CI)"), y = NULL, tag = "Fig 3b",
       subtitle = "Core-combination sensitivity, mothers_lifespan (all PRESSO global p = 1; zero outliers)") +
  theme_pub + theme(axis.text.y = element_text(size = 7.6))
p3 <- p3a / p3b
save_fig(p3, "fig3_pilling_sensitivity", 11, 8)

## ---------- Fig 4: HPA 定位 heatmap + 硒通路中介 forest ----------
hpa <- fread(file.path(base, "results", "hpa_celltype_localization.csv"))
sel_genes <- c("SELENOT", "NDUFB3", "NDUFA9", "KALRN", "SNTA1", "NAAA",
               "S100A8", "S100A9", "S100A12", "FCGR2A")
h <- hpa[gene %in% sel_genes]
cell_cols <- c("brain_celltype_Microglial_cells", "brain_celltype_Astrocytes",
               "brain_celltype_Excitatory_neurons", "brain_celltype_Inhibitory_neurons",
               "brain_celltype_Endothelial_cells", "brain_celltype_Oligodendrocytes",
               "blood_classical-monocyte", "blood_intermediate-monocyte",
               "blood_non-classical-monocyte", "blood_neutrophil",
               "blood_basophil", "blood_total-PBMC")
lab_map <- c(brain_celltype_Microglial_cells = "Microglia",
             brain_celltype_Astrocytes = "Astrocytes",
             brain_celltype_Excitatory_neurons = "Excitatory neurons",
             brain_celltype_Inhibitory_neurons = "Inhibitory neurons",
             brain_celltype_Endothelial_cells = "Endothelial",
             brain_celltype_Oligodendrocytes = "Oligodendrocytes",
             `blood_classical-monocyte` = "c-Monocyte",
             `blood_intermediate-monocyte` = "i-Monocyte",
             `blood_non-classical-monocyte` = "nc-Monocyte",
             blood_neutrophil = "Neutrophil",
             blood_basophil = "Basophil",
             `blood_total-PBMC` = "Total PBMC")
hm <- melt(h, id.vars = "gene", measure.vars = cell_cols)
hm[, cell := lab_map[as.character(variable)]]
hm[, cell := factor(cell, levels = unname(lab_map[c(
  "brain_celltype_Microglial_cells", "brain_celltype_Astrocytes",
  "brain_celltype_Excitatory_neurons", "brain_celltype_Inhibitory_neurons",
  "brain_celltype_Endothelial_cells", "brain_celltype_Oligodendrocytes",
  "blood_classical-monocyte", "blood_intermediate-monocyte",
  "blood_non-classical-monocyte", "blood_neutrophil", "blood_basophil",
  "blood_total-PBMC")]))]
hm[, value := as.numeric(value)]
hm[, gene := factor(gene, levels = sel_genes)]
p4a <- ggplot(hm, aes(x = cell, y = gene, fill = log10(value + 1))) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(value >= 1, formatC(value, format = "f", digits = 1, big.mark = ","), "")),
            size = 2.35, color = ifelse(hm$value > 500, "white", "grey15")) +
  scale_fill_gradient(low = "#F5EEF8", high = "#1A5276", name = expression(log[10](nTPM+1))) +
  labs(x = NULL, y = NULL, tag = "Fig 4a",
       subtitle = "HPA v23 consensus single-cell expression, nTPM (brain parenchyma | blood)") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(face = "bold", size = 8.5))

se1 <- fread(file.path(base, "results", "mr_selenium_pathway.csv"))
se2 <- fread(file.path(base, "results", "mr_selenium_pathway_ext.csv"))
se2 <- se2[protein == "GPX1" & source == "Western2025",
           .(gene_symbol = protein, outcome, method, nsnp, b, se, pval, source)]
se <- rbind(se1[, .(gene_symbol, outcome, method, nsnp, b, se, pval, source)], se2, fill = TRUE)
se[, lab := paste0(gene_symbol, " | ",
                   fifelse(outcome == "mothers_lifespan",
                           "Mother's lifespan", "90th-percentile survival"),
                   "\n(", fifelse(source == "Western2025", "Western 2025 pQTL", "UKB-PPP"), ")")]
se[, sig := fifelse(pval < 0.05, "nominal p < 0.05", "n.s.")]
p4b <- ggplot(se, aes(x = b, y = lab, xmin = b - 1.96 * se, xmax = b + 1.96 * se,
                      color = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55") +
  geom_pointrange(size = 0.35, linewidth = 0.7) +
  scale_color_manual(values = c("nominal p < 0.05" = "#C0392B", "n.s." = "grey55"),
                     name = NULL) +
  labs(x = expression(beta["plasma protein (1 SD) " %->% " longevity"]), y = NULL,
       tag = "Fig 4b",
       subtitle = paste0("Plasma selenium-pathway pQTL MR\n(single-IV Wald; F = 41\u2013196;\n",
                         "6 tests, BH-FDR within outcome)")) +
  theme_pub + theme(axis.text.y = element_text(size = 8.5))
# TXNRD1 90th-percentile CI is very wide: truncate panel and annotate
tx90 <- se[grepl("TXNRD1", lab) & outcome == "survival_90th"]
if (nrow(tx90) == 1) {
  ci_lo <- tx90$b - 1.96 * tx90$se; ci_hi <- tx90$b + 1.96 * tx90$se
  p4b <- p4b +
    coord_cartesian(xlim = c(-0.35, 0.35), clip = "off") +
    annotate("text", x = 0.345, y = tx90$lab, hjust = 1.02, vjust = 2.6,
             size = 2.45, color = "grey30",
             label = sprintf("95%% CI (%.2f, %.2f) truncated;\nestimate null (p = %.2f)",
                             ci_lo, ci_hi, tx90$pval))
}
p4 <- p4a + p4b + plot_layout(widths = c(1.5, 1))
save_fig(p4, "fig4_hpa_selenium", 12.5, 5.6)

cat("=== DONE ===\n")
