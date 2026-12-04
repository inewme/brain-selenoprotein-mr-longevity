# 26_genelevel_timmers.R — 四期: 独立队列复制 1/2 — Timmers 2019 (1,012,240 父母寿命, UKB+LifeGen)
# 基因级 v4 设计原样复刻 (与 17_gene_level_enrich.R 同窗口/同分层): epi TSS±50kb, mean(-log10P), n_snp log2 桶 Z
# GWAS: lifegen_phase2_bothpl_alldr (HRC, GRCh37, 与 GCST008598 同坐标系, 免 liftOver)
# 输出: results/gene_level_timmers.csv
suppressMessages({ library(data.table) })
base <- "d:/code/bioinformatics/life/sl"
res <- file.path(base, "results"); ref <- file.path(base, "data/ref")
cat("=== 26_genelevel_timmers.R ===\n")

## 1. epi 基因坐标 + symbol (与 17 号一致)
epi <- fread(file.path(ref, "smr_besd", "cis-eQTLs-full_eQTLGen_AF_incl_nr_formatted_20191212.new.txt_besd-dense.epi"), header = TRUE)
setnames(epi, 1:4, c("chr", "ensg", "bp_from", "bp_to"))
epi[, tss := round((bp_from + bp_to) / 2)]
cat("epi genes:", nrow(epi), "\n")

gtf <- fread(file.path(ref, "gencode.v44.annotation.gtf.gz"), header = FALSE, skip = 3,
             sep = "\t", select = c(3, 9), col.names = c("type", "attr"), showProgress = FALSE)
gtf <- gtf[type == "gene"]
s2e <- data.table(gene = sub('^.*gene_name "([^"]+)".*$', "\\1", gtf$attr),
                  ensg = sub("\\.[0-9]+$", "", sub('^.*gene_id "([^"]+)".*$', "\\1", gtf$attr)))
s2e <- unique(s2e, by = "ensg")
rm(gtf); invisible(gc())

## 2. Timmers 全表
cat("读取 Timmers lifegen ...\n")
g <- fread(file.path(ref, "lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz"), showProgress = FALSE,
           select = c("chr", "pos", "p", "freq1"))
setnames(g, c("chr", "pos", "p", "eaf"))
g <- g[!is.na(p) & p > 0 & !is.na(pos)]
g[, lp := -log10(p)]
cat("Timmers SNPs:", nrow(g), "\n")

## 3. 窗口聚合 (同 17 号)
W <- 50000L
agg_list <- list()
for (ch in sort(unique(epi$chr))) {
  gg <- epi[chr == ch][order(tss)]
  if (!nrow(gg)) next
  gg2 <- gg[, .(chr, s = tss - W, e = tss + W, ensg)]
  setkey(gg2, chr, s, e)
  ggw <- g[chr == ch][, .(chr, s = pos, e = pos, lp, eaf)]
  setkey(ggw, chr, s, e)
  hits <- foverlaps(ggw, gg2, type = "any", nomatch = 0L)
  agg_list[[length(agg_list) + 1]] <- hits[
    , .(n_snp = .N, stat = mean(lp), eaf_med = median(eaf)), by = ensg]
  cat("chr", ch, "done\n")
}
agg <- rbindlist(agg_list)
cat("基因×窗口聚合:", nrow(agg), "\n")
rm(g); invisible(gc())

## 4. 分层背景 Z (同 17 号: n_snp log2 桶)
agg[, bin := pmax(1L, round(log2(n_snp)))]
agg[, z := (stat - mean(stat)) / pmax(sd(stat), 1e-6), by = bin]
agg[, p_norm := pnorm(-z)]
agg[, p_bonf := pmin(1, p_norm * .N)]
agg[, fdr := pmin(1, p.adjust(p_norm, "BH"))]

## 5. symbol + 输出
agg <- s2e[agg, on = "ensg"]
setorder(agg, p_norm)
out <- agg[, .(ensg, gene, n_snp, stat, z, p_norm, p_bonf, fdr, eaf_med)]
fwrite(out, file.path(res, "gene_level_timmers.csv"))
cat("\n=== Timmers gene-level top30 ===\n")
print(head(out[, .(gene, ensg, n_snp, stat, z, p_norm, fdr)], 30), digits = 3)
cat("\n候选基因:\n")
cand <- c("SELENOT", "NAAA", "NDUFB3", "S100A8", "S100A9", "S100A12", "SOCS3",
          "PPEF2", "KALRN", "NDUFA9", "SNTA1", "FCGR2A", "MAP1LC3A", "ARF3")
print(out[gene %in% cand], digits = 3)
cat("=== DONE ===\n")
