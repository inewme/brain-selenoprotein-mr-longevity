# 59_graphical_abstract.R — Aging Cell graphical abstract (50 x 60 mm portrait)
# 三层证据流程: 脑 cis-eQTL MR (方向一致 nominal) -> 表达随龄下降 (供者水平聚合)
# -> 血浆硒通路反向中介 => 精调硒稳态假说
suppressMessages({ library(ggplot2) })
fig_dir <- "d:/code/bioinformatics/life/sl/manuscript/figures"

blk <- function(x, y, w, h, fill) geom_rect(aes_(xmin = x, xmax = x + w, ymin = y, ymax = y + h),
                                            fill = fill, color = "grey35", linewidth = 0.35)
arrow <- function(x, y1, y2) annotate("segment", x = x, xend = x, y = y1, yend = y2,
                                      arrow = grid::arrow(length = unit(1.8, "mm")), linewidth = 0.5, color = "grey30")

p <- ggplot() +
  coord_cartesian(xlim = c(0, 10), ylim = c(0, 12.2), clip = "off") +
  xlim(0, 10) + ylim(0, 12.2) +
  # 标题条
  annotate("text", x = 5, y = 11.4, label = "Brain selenium homeostasis\nand human longevity",
           size = 2.2, fontface = "bold") +
  # 层 1: MR
  blk(0.3, 7.4, 5.4, 2.0, "#EAF2FB") +
  annotate("text", x = 3.0, y = 8.85, size = 1.8, fontface = "bold",
           label = "Brain cis-eQTL MR (LD-pruned)") +
  annotate("text", x = 3.0, y = 7.95, size = 1.55, lineheight = 0.95,
           label = "SELENOT expression, BA9\nprotective direction, 5/5 axes (nominal)") +
  annotate("text", x = 8.0, y = 8.5, size = 1.4, lineheight = 0.95, color = "#1F5FBF",
           label = "P = 0.004\u20130.15\nno FDR survival") +
  arrow(3.0, 7.35, 6.75) +
  # 层 2: 表达-年龄
  blk(0.3, 3.9, 5.4, 2.0, "#EAF7EC") +
  annotate("text", x = 3.0, y = 5.35, size = 1.8, fontface = "bold",
           label = "Expression\u2013age (replicated)") +
  annotate("text", x = 3.0, y = 4.45, size = 1.55, lineheight = 0.95,
           label = "Brain SELENOT declines with age\nGTEx, 382 donors: p = 5.0 \u00d7 10\u207b\u2076") +
  annotate("text", x = 8.0, y = 4.9, size = 1.4, lineheight = 0.95, color = "#1E8449",
           label = "oligodendrocytes\n+ astrocytes") +
  arrow(3.0, 3.85, 3.35) +
  # 层 3: 中介反向
  blk(0.3, 0.5, 5.4, 2.0, "#FDF3E7") +
  annotate("text", x = 3.0, y = 1.95, size = 1.8, fontface = "bold",
           label = "Plasma selenium pQTLs") +
  annotate("text", x = 3.0, y = 1.05, size = 1.55, lineheight = 0.95,
           label = "SELENOP / TXNRD1 / GPX1\nopposite direction (nominal)") +
  annotate("text", x = 8.0, y = 1.5, size = 1.4, lineheight = 0.95, color = "#C0392B",
           label = "\u21d2 finely tuned\nselenium homeostasis") +
  # 底注
  annotate("text", x = 5, y = 0.12, size = 1.3, color = "grey35",
           label = "All genetic claims nominal; full multiple-testing structure reported") +
  theme_void() +
  theme(plot.margin = margin(2, 2, 2, 2))

ggsave(file.path(fig_dir, "graphical_abstract.png"), p, width = 50, height = 60,
       units = "mm", dpi = 600, bg = "white")
ggsave(file.path(fig_dir, "graphical_abstract.tiff"), p, width = 50, height = 60,
       units = "mm", dpi = 600, bg = "white", compression = "lzw")
cat("graphical abstract saved\n")
