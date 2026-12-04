# 29b_probe_ids.R — 探测候选第三队列 ID（gwasinfo 带向量, 避开全表超时）
suppressMessages({ library(ieugwasr) })
ids <- c(
  paste0("ebi-a-GCST006", 680:710),
  paste0("ebi-a-GCST008", 595:615),
  "ukb-d-1807", "ukb-d-1808", "ukb-b-1807", "ukb-b-1808",
  "ieu-a-1184", "ieu-a-1185")
ok <- ids %in% c("ebi-a-GCST006699", "ebi-a-GCST008598")
cat("探测中...\n")
suppressMessages(library(data.table))
out <- list()
for (grp in split(ids, ceiling(seq_along(ids) / 25))) {
  r <- tryCatch(gwasinfo(grp), error = function(e) NULL)
  if (!is.null(r) && nrow(r) > 0) out[[length(out) + 1]] <- as.data.table(r)
  Sys.sleep(1)
}
out <- rbindlist(out, fill = TRUE)
if (nrow(out)) {
  out <- out[order(-as.numeric(out$sample_size)),
             c("id", "trait", "year", "author", "population", "nsnp", "sample_size", "consortium")]
  out$trait <- substr(out$trait, 1, 110)
  cat("命中:", nrow(out), "\n")
  print(out, right = FALSE)
} else cat("无命中\n")
