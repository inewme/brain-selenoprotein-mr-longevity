# 05b_mr_hubs.R — WGCNA 枢纽基因（不在 meta top-300 内的）补跑 MR
# 与 05_mr.R 同一框架；候选 = wgcna_hubs.csv 的 30 个 hub - 已覆盖基因
# 映射用 GENCODE（完整版已就位）
# 输出: results/mr_hubs_longevity.csv, results/mr_hubs_ad.csv

suppressMessages({
  library(ieugwasr)
  library(TwoSampleMR)
  library(data.table)
})

base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
setwd(base)

cat("=== 05b_mr_hubs.R ===\n")

hubs <- fread(file.path(res_dir, "wgcna_hubs.csv"))
meta <- fread(file.path(res_dir, "DEG_GSE11882_meta_crossregion.csv"))
meta <- meta[!grepl("///", gene_symbol)]
meta <- meta[!grepl("^(HLA|MT-|IG|LINC)", gene_symbol)]
meta <- meta[order(fdr_meta)]
top300 <- head(meta$gene_symbol, 300)

genes <- setdiff(unique(hubs$gene), top300)
cat("hub 基因:", length(unique(hubs$gene)), "，其中已在 meta top-300:",
    length(intersect(unique(hubs$gene), top300)), "，本批补跑:", length(genes), "\n")

## symbol -> ENSG（GENCODE，fread 直读 gz）
gtf <- file.path(base, "data/ref/gencode.v44.annotation.gtf.gz")
gt <- fread(gtf, header = FALSE, skip = 3, sep = "\t",
            select = c(3, 9), col.names = c("type", "attr"), showProgress = FALSE)
gt <- gt[type == "gene"]
s2e <- data.table(
  gene_symbol = sub('^.*gene_name "([^"]+)".*$', "\\1", gt$attr),
  ensg = sub("\\.[0-9]+$", "", sub('^.*gene_id "([^"]+)".*$', "\\1", gt$attr))
)
s2e <- unique(s2e)
rm(gt); invisible(gc())
cand <- s2e[gene_symbol %in% genes]
cand <- unique(cand, by = "gene_symbol")
cat("匹配到 ENSG:", nrow(cand), "/", length(genes), "\n")
missing <- setdiff(genes, cand$gene_symbol)
if (length(missing)) cat("无 ENSG（跳过）:", paste(missing, collapse = ", "), "\n")

run_outcome <- function(cand, outcome_id) {
  rows <- list()
  for (i in seq_len(nrow(cand))) {
    g <- cand$gene_symbol[i]; ensg <- cand$ensg[i]
    eq_id <- paste0("eqtl-a-", ensg)
    message(sprintf("[%d/%d] %s (%s)", i, nrow(cand), g, eq_id))
    # 暴露缓存：查过一次即落盘，换结局/重跑不再打 API
    cache_f <- file.path(res_dir, "eqtl_cache", paste0(ensg, ".rds"))
    exp_dat <- tryCatch(readRDS(cache_f), error = function(e) NULL)
    if (is.null(exp_dat)) {
      exp_raw <- tryCatch(tophits(eq_id, pval = 1e-5), error = function(e) NULL)
      if (is.null(exp_raw) || nrow(exp_raw) == 0) { message("  无工具变量，跳过"); next }
      exp_dat <- format_data(data.frame(
        SNP = exp_raw$rsid, beta = exp_raw$beta, se = exp_raw$se,
        pval = exp_raw$p, effect_allele = exp_raw$ea, other_allele = exp_raw$nea,
        eaf = exp_raw$eaf, samplesize = exp_raw$n,
        Phenotype = g, id = eq_id, stringsAsFactors = FALSE
      ), type = "exposure", min_pval = 1e-300)
      if (is.null(exp_dat) || nrow(exp_dat) == 0) { message("  暴露格式化失败"); next }
      exp_dat <- tryCatch(clump_data(exp_dat, clump_r2 = 0.01),
                          error = function(e) { message("  clump 失败，用原始 tophits"); exp_dat })
      dir.create(dirname(cache_f), showWarnings = FALSE)
      saveRDS(exp_dat, cache_f)
    } else message("  使用缓存暴露")
    out_dat <- tryCatch(extract_outcome_data(exp_dat$SNP, outcomes = outcome_id),
                        error = function(e) { message("  结局提取失败: ", conditionMessage(e)); NULL })
    if (is.null(out_dat) || nrow(out_dat) == 0) next
    dat <- tryCatch(harmonise_data(exp_dat, out_dat, action = 2), error = function(e) NULL)
    if (is.null(dat) || nrow(dat) == 0) next
    nsnp <- length(unique(dat$SNP))
    methods <- if (nsnp == 1) "mr_wald_ratio" else
      c("mr_ivw", "mr_weighted_median", "mr_weighted_mode",
        if (nsnp >= 3) "mr_egger_regression")
    mr_res <- tryCatch(mr(dat, method_list = methods), error = function(e) NULL)
    if (is.null(mr_res) || nrow(mr_res) == 0) next
    mr_res$gene_symbol <- g
    mr_res$wgcna_module <- hubs$module[match(g, hubs$gene)]
    if (nsnp >= 3) {
      eg <- tryCatch(mr_pleiotropy_test(dat), error = function(e) NULL)
      if (!is.null(eg)) mr_res$egger_p <- eg$pval[eg$method == "MR Egger"][1]
    }
    rows[[length(rows) + 1]] <- as.data.frame(mr_res)
  }
  if (length(rows) == 0) return(NULL)
  rbindlist(rows, fill = TRUE)
}

cat("\n--- 结局 1: 父母长寿 (ebi-a-GCST006699) ---\n")
mr_lon <- run_outcome(cand, "ebi-a-GCST006699")
cat("\n--- 结局 2: 阿尔茨海默病 (ieu-a-297) ---\n")
mr_ad <- run_outcome(cand, "ieu-a-297")

fmt <- function(df) {
  if (is.null(df)) return(NULL)
  df <- as.data.table(df)
  keep <- df[method %in% c("Wald ratio", "Inverse variance weighted")]
  keep[, fdr := p.adjust(pval, "BH")]
  setorder(keep, pval)
  keep[]
}
if (!is.null(mr_lon)) fwrite(fmt(mr_lon), file.path(res_dir, "mr_hubs_longevity.csv"))
if (!is.null(mr_ad))  fwrite(fmt(mr_ad),  file.path(res_dir, "mr_hubs_ad.csv"))

cat("\n=== 完成 ===\n")
if (!is.null(mr_lon)) {
  cat("\n长寿 MR top:\n")
  print(head(fmt(mr_lon)[, .(gene_symbol, wgcna_module, nsnp, b, se, pval, fdr)], 15))
}
if (!is.null(mr_ad)) {
  cat("\nAD MR top:\n")
  print(head(fmt(mr_ad)[, .(gene_symbol, wgcna_module, nsnp, b, se, pval, fdr)], 15))
}
