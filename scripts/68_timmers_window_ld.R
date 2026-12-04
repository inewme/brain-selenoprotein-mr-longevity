# 68_timmers_window_ld.R — 第六轮 M7 补齐: Timmers 修正 SELENOT 窗口 top SNP + 两 GWAS 修正窗口
# top SNP 与 3 个 MR lead 的 LD (1000G EUR)。GCST008598 窗口 top20 已由 67 号存盘。
suppressMessages({ library(data.table) })
base <- "d:/code/bioinformatics/life/sl"
res <- file.path(base, "results"); ref <- file.path(base, "data/ref")
cat("=== 68_timmers_window_ld.R ===\n")

gmap <- fread(file.path(res, "gencode_epigene_b37.csv"))
sel <- gmap[ensg == "ENSG00000198843"]
lo <- min(as.numeric(sel$start37), as.numeric(sel$end37)) - 50000
hi <- max(as.numeric(sel$start37), as.numeric(sel$end37)) + 50000
cat("SELENOT 修正窗口: chr3:", lo, "-", hi, "\n")

g2 <- fread(file.path(ref, "lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz"), showProgress = FALSE,
            select = c("chr", "pos", "rsid", "p"))
w2 <- g2[chr == 3 & pos >= lo & pos <= hi & !is.na(p)][order(p)][1:20]
w2[, lp := -log10(p)]
cat("Timmers 修正窗口 top10:\n")
print(w2[1:10, .(pos, rsid, p, lp)])
fwrite(w2, file.path(res, "selenot_window_corrected_topsnps_timmers.csv"))

## plink LD: leads + 两 GWAS 窗口 top SNP (映射到 1000G rsid)
bim <- fread(file.path(ref, "1000G_Phase3_plinkfiles", "1000G_EUR_Phase3_plink", "1000G.EUR.QC.3.bim"),
             header = FALSE, col.names = c("chr", "rsid", "cm", "pos", "a1", "a2"))
t1 <- fread(file.path(res, "selenot_window_corrected_topsnps_gcst008598.csv"))
m1 <- bim[pos %in% t1$pos]
cat("1000G 命中 GCST008598 top20:", nrow(m1), "/", nrow(t1), "\n")
snps <- unique(c("rs113159855", "rs2049227", "rs10935815", m1$rsid, w2$rsid))
writeLines(snps, file.path(res, "round6_ld_snps_corrected.txt"))
plink <- file.path(base, "tools", "plink", "plink.exe")
bfile <- file.path(ref, "1000G_Phase3_plinkfiles", "1000G_EUR_Phase3_plink", "1000G.EUR.QC.3")
system(sprintf('"%s" --bfile "%s" --extract "%s" --r2 --ld-window-kb 300 --ld-window 999999 --ld-window-r2 0 --out "%s"',
               plink, bfile, file.path(res, "round6_ld_snps_corrected.txt"),
               file.path(res, "round6_lead_ld_corrected")))
ldf <- file.path(res, "round6_lead_ld_corrected.ld")
if (file.exists(ldf)) {
  ld <- fread(ldf)
  cat("\n=== LD r²: leads vs 修正窗口 top SNP ===\n")
  print(ld[order(-R2)])
  fwrite(ld, file.path(res, "round6_lead_ld_corrected_pairs.csv"))
} else cat("!! plink .ld 未生成\n")
cat("=== DONE 68 ===\n")
