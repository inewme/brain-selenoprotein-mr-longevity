# 15_pqtl_scan.R — 扫描 OpenGWAS prot-a pQTL，匹配目标基因蛋白
suppressMessages({ library(ieugwasr); library(data.table) })
base <- "d:/code/bioinformatics/life/sl"
TARGETS <- c("ATP2B1", "IL6ST", "CD63", "HDAC9", "NOTCH2", "SCN3A",
             "CHRM3", "ACACB", "NT5E", "PDE7A", "DYRK2", "TGFB1",
             "ARHGAP30", "MAPK9", "PRKG2", "FCGR2A", "TYROBP", "CUL2")
cat("目标蛋白:", length(TARGETS), "\n")

all_rows <- list()
for (start in seq(1, 2600, by = 200)) {
  ids <- sprintf("prot-a-%d", start:(start + 199))
  r <- tryCatch(gwasinfo(ids), error = function(e) NULL)
  if (is.null(r) || nrow(r) == 0) next
  all_rows[[length(all_rows) + 1]] <- as.data.table(r)
}
prot <- rbindlist(all_rows, fill = TRUE)
cat("拉取 prot-a 数据集:", nrow(prot), "\n")
prot[, population := NULL]
fwrite(prot, file.path(base, "results", "pqtl_catalog.csv"))

hits <- prot[trait %in% TARGETS]
cat("目标蛋白匹配:", nrow(hits), "\n")
if (nrow(hits)) {
  fwrite(hits, file.path(base, "results", "pqtl_targets.csv"))
  print(hits[, .(id, trait, year)])
}
cat("=== DONE ===\n")
