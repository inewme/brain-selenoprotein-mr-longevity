# 56_fig23_ldpruned.R — 重生成 Fig 2/3 (LD 剪枝主构型, 审稿修订配套)
# 数据: results/mr_core_ldpruned.csv + mr_ukb_pilling_ldpruned.csv (主构型, 单 IV Wald)
#       results/reverse_window_check_1mb.csv (±1Mb 窗口汇总)
#       results/mr_gtex_signif.csv / mr_gtex_signif_timmers.csv / mr_ukb_pilling.csv (unpruned 对照)
# 输出: manuscript/figures/fig2_forest_selenot_ldpruned.{png,pdf}
#       manuscript/figures/fig3_ukb_window_ldpruned.{png,pdf}
# 措辞约束: 图内文字用 nominal / causal consistency, 不作"确证"
suppressMessages({
  library(data.table); library(ggplot2); library(patchwork)
})
base <- "d:/code/bioinformatics/life/sl"
fig_dir <- file.path(base, "manuscript", "figures")
res_dir <- file.path(base, "results")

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

reg_cols <- c("BA9 (frontal cortex)" = "#1F5FBF",
              "Cerebellum" = "#B7950B",
              "Cerebellar hemisphere" = "#1E8449")
region_lab <- c(Brain_Frontal_Cortex_BA9 = "BA9 (frontal cortex)",
                Brain_Cerebellum = "Cerebellum",
                Brain_Cerebellar_Hemisphere = "Cerebellar hemisphere")
UKB_AXES <- c("father_attained", "mother_attained", "combined_attained")

## ---------- Fig 2: SELENOT 剪枝后单 IV Wald, 6 结局轴 × 3 区 ----------
core <- fread(file.path(res_dir, "mr_core_ldpruned.csv"))
ukbp <- fread(file.path(res_dir, "mr_ukb_pilling_ldpruned.csv"))
d2 <- rbind(core, ukbp, fill = TRUE)
d2 <- d2[gene_symbol == "SELENOT" & method == "Wald ratio" &
         region %in% names(region_lab)]
stopifnot(nrow(d2) == 18)
# 方向校准: UKB attained-age 三轴为 hazard 尺度 (负=保护), 取负号使正=保护; 其余原生正=保护
d2[, bcal := fifelse(outcome %in% UKB_AXES, -b, b)]
d2[, secal := se]
d2[, reglab := factor(region_lab[region], levels = names(reg_cols))]
out_levels <- c("mothers_lifespan", "timmers_lifespan", "survival_90th",
                "father_attained", "combined_attained", "mother_attained")
# MDE (80% power, ~2.8 x SE) per outcome axis, min-max across the three regions
d2[, mde := 2.8 * secal]
mde_rng <- d2[, .(lo = min(mde), hi = max(mde)), by = outcome]
mk_lab <- function(o, base) {
  r <- mde_rng[outcome == o]
  if (!nrow(r)) return(base)
  sprintf("%s\nMDE %s\u2013%s", base, formatC(r$lo, format = "f", digits = 2),
          formatC(r$hi, format = "f", digits = 2))
}
out_lab <- c(
  mothers_lifespan   = mk_lab("mothers_lifespan", "Mother's lifespan\nGCST006699 (years scale)"),
  timmers_lifespan   = mk_lab("timmers_lifespan", "Parental survival\nTimmers (n = 1,012,240)"),
  survival_90th      = mk_lab("survival_90th", "90th-percentile survival\nGCST008598 (extreme longevity)"),
  father_attained    = mk_lab("father_attained", "Father attained age\nUKB (attained-age scale)"),
  combined_attained  = mk_lab("combined_attained", "Parents combined\nUKB (attained-age scale)"),
  mother_attained    = mk_lab("mother_attained", "Mother attained age\nUKB (attained-age scale)"))
d2[, axis := factor(out_lab[outcome], levels = unname(out_lab[out_levels]))]
d2[, sig := fifelse(pval < 0.05, "nominal p < 0.05", "n.s.")]
# p 值标签按点归属精确放置 (R5.2/U1 第四轮): 放弃 position_dodge——两层"面板内实际组数"
# 不同会导致槽位错位 (标签整行偏移); 改为数值化 y 轴 + 固定区域偏移 (BA9 +0.25 / CB 0 / CH -0.25),
# 点与标签共用同一 ynum, 逐点严格对齐
off_map <- c("Brain_Frontal_Cortex_BA9" = 0.25,
             "Brain_Cerebellum" = 0,
             "Brain_Cerebellar_Hemisphere" = -0.25)
d2[, ynum := as.numeric(axis) + off_map[region]]
lab2 <- d2[pval < 0.05]
lab2[, xci := bcal + 1.96 * secal]
p2 <- ggplot(d2, aes(x = bcal, y = ynum,
                     xmin = bcal - 1.96 * secal, xmax = bcal + 1.96 * secal,
                     color = reglab, shape = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55") +
  geom_pointrange(size = 0.34, linewidth = 0.62, fatten = 2.4) +
  geom_text(data = lab2,
            aes(x = xci, y = ynum, label = paste0("p = ", signif(pval, 2)),
                color = reglab),
            hjust = -0.12, vjust = 0.35,
            size = 2.7, fontface = "plain", show.legend = FALSE, inherit.aes = FALSE) +
  scale_y_continuous(breaks = seq_len(nlevels(d2$axis)), labels = levels(d2$axis),
                     expand = expansion(add = 0.55)) +
  scale_color_manual(values = reg_cols, name = "Brain region") +
  scale_shape_manual(values = c("nominal p < 0.05" = 16, "n.s." = 1), name = NULL) +
  labs(x = expression(beta["SELENOT expression " %->% " longevity"] ~
        "(calibrated: positive = longevity-protective, 95% CI)"),
       y = NULL, tag = "Fig 2",
       subtitle = paste0("Primary LD-pruned configuration: single-instrument Wald ratios (r\u00b2 < 0.01). Nominal estimates only \u2014 no BH-FDR survival\n",
                         "(family size 31\u201332 per outcome). Lead IVs: BA9 rs113159855, cerebellum rs2049227, cerebellar hemisphere rs10935815.\n",
                         "MDE at 80% power (\u2248 2.8 \u00d7 SE) annotated per axis; only the Timmers BA9 estimate exceeds its MDE (Table 1; SI Table S6).")) +
  theme_pub +
  theme(axis.text.y = element_text(size = 8.5),
        plot.subtitle = element_text(size = 7.6, color = "grey30"),
        plot.margin = margin(12, 18, 14, 10)) +
  coord_cartesian(clip = "off")
save_fig(p2, "fig2_forest_selenot_ldpruned", 10.5, 7.4)

## ---------- Fig 3a: UKB 三轴剪枝 Wald (hazard 原生尺度, 负=保护) ----------
d3a <- ukbp[gene_symbol == "SELENOT" & method == "Wald ratio" &
            region %in% names(region_lab)]
ax_lab <- c(father_attained = "Father attained age",
            combined_attained = "Parents combined",
            mother_attained = "Mother attained age")
d3a[, reglab := factor(region_lab[region], levels = names(reg_cols))]
d3a[, axl := factor(ax_lab[outcome], levels = c("Father attained age",
                                                 "Parents combined",
                                                 "Mother attained age"))]
p3a <- ggplot(d3a, aes(x = b, y = axl,
                       xmin = b - 1.96 * se, xmax = b + 1.96 * se,
                       color = reglab)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55") +
  geom_pointrange(size = 0.34, linewidth = 0.62, fatten = 2.4,
                  position = position_dodge(width = 0.62)) +
  scale_color_manual(values = reg_cols, name = "Brain region") +
  labs(x = expression(beta ~ "(UKB attained-age scale: negative = protective, 95% CI)"),
       y = NULL, tag = "Fig 3a",
       subtitle = "LD-pruned Wald estimates; beta encoding verified with anchor SNP rs4420638") +
  theme_pub +
  theme(axis.text.y = element_text(size = 9),
        plot.subtitle = element_text(size = 7.6, color = "grey30"))

## ---------- Fig 3b: ±1 Mb 反向因果窗口扫描 ----------
rw <- fread(file.path(res_dir, "reverse_window_check_1mb.csv"))
rw_lab <- c(GCST006699_mothers_age_at_death = "Mother's lifespan",
            GCST008598_survival_90th = "90th-percentile survival",
            timmers_parental_survival = "Parental survival (Timmers)")
rw[, olang := rw_lab[outcome]]
stopifnot(!anyNA(rw$olang))
rw[, olang := factor(paste0(olang, " (", format(n_in_window, big.mark = ","), " variants)"),
                     levels = paste0(rw_lab[c("GCST006699_mothers_age_at_death",
                                              "timmers_parental_survival",
                                              "GCST008598_survival_90th")],
                                     " (", format(rw[match(c("GCST006699_mothers_age_at_death",
                                                             "timmers_parental_survival",
                                                             "GCST008598_survival_90th"), outcome),
                                                   n_in_window], big.mark = ","), " variants)"))]
p3b <- ggplot(rw, aes(x = -log10(min_p), y = olang)) +
  geom_point(color = "#1F5FBF", size = 3.2) +
  geom_vline(xintercept = -log10(5e-8), linetype = "dashed", color = "#C0392B") +
  annotate("text", x = -log10(5e-8), y = 0.58, label = "genome-wide p = 5e-8",
           color = "#C0392B", size = 3, hjust = 1.08) +
  labs(x = expression(-log[10](minimum~p~"in ±1 Mb cis window")), y = NULL, tag = "Fig 3b",
       subtitle = "Reverse-causation scan: zero variants at p < 5e-8 in any outcome") +
  theme_pub +
  theme(axis.text.y = element_text(size = 8.5),
        plot.subtitle = element_text(size = 7.6, color = "grey30")) +
  coord_cartesian(xlim = c(0, 8.4))

## ---------- Fig 3c: BA9 幅度对比 — 剪枝 Wald vs unpruned IVW (反保守) ----------
g_sig  <- fread(file.path(res_dir, "mr_gtex_signif.csv"), fill = TRUE)
g_tm   <- fread(file.path(res_dir, "mr_gtex_signif_timmers.csv"), fill = TRUE)
unp <- rbind(
  g_sig[gene_symbol == "SELENOT" & region == "Brain_Frontal_Cortex_BA9" &
        method == "Inverse variance weighted" &
        outcome %in% c("mothers_lifespan", "survival_90th")],
  g_tm[gene_symbol == "SELENOT" & region == "Brain_Frontal_Cortex_BA9" &
       method == "Inverse variance weighted"],
  ukbp0 <- fread(file.path(res_dir, "mr_ukb_pilling.csv"))[
    gene_symbol == "SELENOT" & region == "Brain_Frontal_Cortex_BA9" &
    method == "Inverse variance weighted"],
  fill = TRUE)
unp[, config := "Unpruned IVW\n(LD-correlated, anticonservative)"]
prn <- d2[region == "Brain_Frontal_Cortex_BA9" & outcome != "survival_90th"]
prn[, config := "LD-pruned Wald\n(1 IV, primary)"]
cmp <- rbind(unp[, .(outcome, pval, config)], prn[, .(outcome, pval, config)], fill = TRUE)
cmp[, axis := factor(out_lab[outcome], levels = unname(out_lab[out_levels]))]
cmp <- cmp[!is.na(axis)]
axis_order <- levels(cmp$axis)[levels(cmp$axis) %in% cmp$axis]
cmp[, axis := factor(axis, levels = axis_order)]
p3c <- ggplot(cmp, aes(x = -log10(pval), y = axis, color = config)) +
  geom_point(size = 3.2, position = position_dodge(width = 0.6)) +
  scale_color_manual(values = c("Unpruned IVW\n(LD-correlated, anticonservative)" = "#C0392B",
                                "LD-pruned Wald\n(1 IV, primary)" = "#1F5FBF"), name = NULL) +
  labs(x = expression(-log[10](nominal~P)), y = NULL, tag = "Fig 3c",
       subtitle = paste0("BA9: LD correlation inflates nominal P by orders of magnitude\n",
                         "(anticonservative LD-naive IVW \u2014 demonstration of the failure mode, not evidence)")) +
  theme_pub +
  theme(axis.text.y = element_text(size = 8.5),
        plot.subtitle = element_text(size = 7.6, color = "grey30"))

p3 <- p3a / (p3b | p3c) + plot_layout(heights = c(1, 1.05))
save_fig(p3, "fig3_ukb_window_ldpruned", 11.5, 9)

cat("=== DONE ===\n")
