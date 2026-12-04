# 67_screen_corrected.R — 第六轮 M7 + screen 错位 bug 修复: 正确基因坐标的基因级 screen 重算
# 背景: 17/26 号脚本用 epi col4/2 当窗口中心 (epi col3=0), 所有窗口错位至 end/2。
# 修复: GENCODE v44 lift b37 基因体 ±50kb (66 号产物), 同统计机制 (mean(-log10p),
#       n_snp log2 分桶分层 Z, Bonferroni/BH), 对 GCST008598 与 Timmers 两 GWAS 重算。
# 附加: 修正后 SELENOT 窗口 top SNP 提取 + 与 3 个 MR lead 的 LD (1000G EUR)。
suppressMessages({ library(data.table) })
base <- "d:/code/bioinformatics/life/sl"
res <- file.path(base, "results"); ref <- file.path(base, "data/ref")
cat("=== 67_screen_corrected.R ===\n")

gmap <- fread(file.path(res, "gencode_epigene_b37.csv"))
gmap <- gmap[start37 != "" & end37 != ""][, start37 := as.numeric(start37)][, end37 := as.numeric(end37)]
gmap[, lo37 := pmin(start37, end37)]
gmap[, hi37 := pmax(start37, end37)]
gmap[, sym := ""]
cat("lift 成功基因:", nrow(gmap), "\n")

run_screen <- function(g, gene_col, pos_col, p_col, label) {
  setnames(g, c(gene_col, pos_col, p_col), c("chr", "pos", "p"))
  g <- g[!is.na(p) & p > 0 & !is.na(pos)][, chr := as.integer(chr)]
  cat(label, "GWAS SNP:", nrow(g), "\n")
  gl <- gmap[, .(chr = as.integer(chr37), s = lo37 - 50000, e = hi37 + 50000, ensg)][order(chr, s)]
  gl <- gl[!is.na(s) & !is.na(e) & s <= e]
  setkey(gl, chr, s, e)
  agg_list <- list()
  for (ch in sort(unique(gl$chr))) {
    gg2 <- gl[chr == ch]
    if (!nrow(gg2)) next
    ggw <- g[chr == ch][, .(chr, s = pos, e = pos, lp = -log10(p))]
    setkey(ggw, chr, s, e)
    hits <- foverlaps(ggw, gg2, type = "any", nomatch = 0L)
    if (!nrow(hits)) next
    agg_list[[length(agg_list) + 1]] <- hits[, .(n_snp = .N, stat = mean(lp)), by = ensg]
  }
  agg <- rbindlist(agg_list)
  agg[, bin := pmax(1L, round(log2(n_snp)))]
  agg[, z := (stat - mean(stat)) / pmax(sd(stat), 1e-6), by = bin]
  agg[, p_norm := pnorm(-z)]
  agg[, p_bonf := pmin(1, p_norm * .N)]
  agg[, fdr := pmin(1, p.adjust(p_norm, "BH"))]
  agg <- gmap[agg, on = "ensg"]
  setorder(agg, p_norm)
  agg[, rank := seq_len(.N)]
  cat(label, "有窗口 SNP 的基因:", nrow(agg), "\n")
  print(head(agg[, .(rank, gene = ensg, n_snp, stat, z, p_norm, fdr)], 15), digits = 3)
  agg
}

## GCST008598
cat("--- GCST008598 ---\n")
g1 <- fread(file.path(ref, "GCST008598_Results_90th_percentile.txt.gz"), showProgress = FALSE,
            select = c("Chr", "Position", "P-value"))
agg1 <- run_screen(g1, "Chr", "Position", "P-value", "GCST008598")
fwrite(agg1[, .(rank, ensg, chr37, start37, end37, n_snp, stat, z, p_norm, p_bonf, fdr)],
       file.path(res, "gene_level_enrich_corrected.csv"))

## Timmers
cat("--- Timmers lifegen ---\n")
g2 <- fread(file.path(ref, "lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz"), showProgress = FALSE,
            select = c("chr", "pos", "p"))
agg2 <- run_screen(g2, "chr", "pos", "p", "Timmers")
fwrite(agg2[, .(rank, ensg, chr37, start37, end37, n_snp, stat, z, p_norm, p_bonf, fdr)],
       file.path(res, "gene_level_timmers_corrected.csv"))

## 关键基因新旧对照 (旧 screen 的候选)
cand <- c("ENSG00000198843", "ENSG00000160145", "ENSG00000139180", "ENSG00000101400",
          "ENSG00000070961", "ENSG00000143226", "ENSG00000138744", "ENSG00000119013",
          "ENSG00000156194", "ENSG00000134287")
cat("\n=== 候选基因修正后排位 (GCST008598 | Timmers) ===\n")
print(agg1[ensg %in% cand, .(ensg, n_snp, stat = round(stat, 3), z = round(z, 2), p_norm = signif(p_norm, 3), rank, fdr = signif(fdr, 3))])
print(agg2[ensg %in% cand, .(ensg, n_snp, stat = round(stat, 3), z = round(z, 2), p_norm = signif(p_norm, 3), rank, fdr = signif(fdr, 3))])

## SELENOT 修正窗口 (gene body ±50kb) top SNP
sel <- gmap[ensg == "ENSG00000198843"]
cat("\nSELENOT b37 span:", sel$chr37, sel$lo37, "-", sel$hi37, "\n")
lo <- sel$lo37 - 50000; hi <- sel$hi37 + 50000
w1 <- g1[chr == 3 & pos >= lo & pos <= hi & !is.na(p)][order(p)]
w1[, lp := -log10(p)]
cat("GCST008598 修正窗口 SNP:", nrow(w1), " minp:", signif(min(w1$p), 3), " mean(-log10p):", signif(mean(w1$lp), 4), "\n")
cat("GCST008598 修正窗口 top10:\n")
print(head(w1[, .(pos, b = NA, p, lp)], 10))
fwrite(head(w1[, .(pos, p)], 20), file.path(res, "selenot_window_corrected_topsnps_gcst008598.csv"))

w2 <- g2[chr == 3 & pos >= lo & pos <= hi & !is.na(p)][order(p)]
w2[, lp := -log10(p)]
cat("Timmers 修正窗口 SNP:", nrow(w2), " minp:", signif(min(w2$p), 3), " mean(-log10p):", signif(mean(w2$lp), 4), "\n")
cat("Timmers 修正窗口 top10:\n")
print(head(w2[, .(pos, rsid, p, lp)], 10))
fwrite(head(w2[, .(pos, rsid, p)], 20), file.path(res, "selenot_window_corrected_topsnps_timmers.csv"))

## 位置 -> 1000G rsid, LD vs 3 leads
bim <- fread(file.path(ref, "1000G_Phase3_plinkfiles", "1000G_EUR_Phase3_plink", "1000G.EUR.QC.3.bim"),
             header = FALSE, col.names = c("chr", "rsid", "cm", "pos", "a1", "a2"))
tops1 <- head(w1, 10)$pos; tops2 <- head(w2, 10)$pos
m1 <- bim[pos %in% tops1]; m2 <- bim[pos %in% tops2]
cat("\n1000G 命中 (GCST008598 top10):", nrow(m1), " (Timmers top10):", nrow(m2), "\n")
snps <- unique(c("rs113159855", "rs2049227", "rs10935815", m1$rsid, m2$rsid))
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
}
cat("=== DONE 67 ===\n")
