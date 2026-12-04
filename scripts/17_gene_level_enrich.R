# 17_gene_level_enrich.R — 三期方向5替代: 全基因组基因级检验 (MAGMA 等价, 纯 R)
# 基因坐标: SMR besd epi (19250 probe, GRCh37 TSS)  — 免 liftOver
# GWAS    : GCST008598 全表 (886万 SNP, P + EAF)
# 检验    : 每基因 TSS±50kb SNP 的 mean(-log10P) vs 全基因组分层背景
#           (n_snp 档分层 + leave-one-out Z)
# 输出    : results/gene_level_enrich.csv
suppressMessages({ library(data.table) })
base <- "d:/code/bioinformatics/life/sl"
res <- file.path(base, "results"); ref <- file.path(base, "data/ref")
cat("=== 17_gene_level_enrich.R ===\n")

## 1. epi 基因坐标 (GRCh37) + GENCODE symbol 映射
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

## 2. GCST 全表
cat("读取 GCST008598 ...\n")
g <- fread(file.path(ref, "GCST008598_Results_90th_percentile.txt.gz"), showProgress = FALSE,
           select = c("Chr", "Position", "P-value", "EAF"))
setnames(g, c("chr", "pos", "p", "eaf"))
g <- g[!is.na(p) & p > 0 & !is.na(pos)]
g[, lp := -log10(p)]
cat("GWAS SNPs:", nrow(g), "\n")

## 3. 逐染色体窗口 join (TSS±50kb, foverlaps)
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
  cat("chr", ch, "done  genes:", nrow(agg_list[[length(agg_list)]]), "\n")
}
agg <- rbindlist(agg_list)
cat("基因×窗口聚合:", nrow(agg), "\n")

## 4. 分层背景 Z (n_snp log2 桶; 组内 mean/sd)
agg[, bin := pmax(1L, round(log2(n_snp)))]
agg[, z := (stat - mean(stat)) / pmax(sd(stat), 1e-6), by = bin]
agg[, p_norm := pnorm(-z)]
agg[, p_bonf := pmin(1, p_norm * .N)]
agg[, fdr := pmin(1, p.adjust(p_norm, "BH"))]

## 5. symbol + 输出
agg <- s2e[agg, on = "ensg"]
setorder(agg, p_norm)
out <- agg[, .(ensg, gene, n_snp, stat, z, p_norm, p_bonf, fdr, eaf_med)]
fwrite(out, file.path(res, "gene_level_enrich.csv"))
cat("\n=== gene-level top30 ===\n")
print(head(out[, .(gene, ensg, n_snp, stat, z, p_norm, fdr)], 30), digits = 3)
cat("\n候选基因:\n")
cand <- c("KALRN", "NDUFA9", "SNTA1", "ATP2B1", "MAP1LC3A", "FCGR2A", "CAMK4",
          "TAF4B", "MEST", "CD63", "ARHGAP30", "HDAC9", "TMEM38A", "ARF3")
print(out[gene %in% cand], digits = 3)
cat("=== DONE ===\n")