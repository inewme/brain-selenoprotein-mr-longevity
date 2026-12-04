# 05_mr.R — L2 因果桥：候选基因 cis-eQTL（暴露）→ 长寿 / AD（结局）两样本 MR
#
# 暴露：eqtl-a-<ENSG>（Vosa 2018 / eQTLGen，全血 cis-eQTL，OpenGWAS）
# 结局：ebi-a-GCST006699（父母长寿：母亲去世年龄，n=246,941）
#       ieu-a-297（阿尔茨海默病，Lambert 2013）
# 用法：Rscript 05_mr.R [N基因]   （默认 30，试点用；全量传 0 或大数）
#
# 输出：results/mr_longevity.csv, results/mr_ad.csv, results/mr_gene_map.rds

suppressMessages({
  library(ieugwasr)
  library(TwoSampleMR)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
N_GENES <- if (length(args) >= 1) as.integer(args[1]) else 30

base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
dir.create(res_dir, showWarnings = FALSE)
setwd(base)

cat("=== 05_mr.R | pilot N =", N_GENES, "===\n")

## 1. 候选基因：跨区 meta FDR 显著（或试点取前 N），清洗符号
meta <- fread(file.path(res_dir, "DEG_GSE11882_meta_crossregion.csv"))
meta <- meta[!grepl("///", gene_symbol)]
meta <- meta[!grepl("^(HLA|MT-|IG|LINC)", gene_symbol)]
meta <- meta[order(fdr_meta)]
if (N_GENES > 0) meta <- head(meta, N_GENES)
genes <- meta$gene_symbol
cat("候选基因:", length(genes), "个（FDR 最小", signif(min(meta$fdr_meta), 3),
    "，最大", signif(max(meta$fdr_meta), 3), "）\n")

## 2. symbol -> ENSG 映射（GENCODE）
ensg_cache <- file.path(res_dir, "symbol_to_ensg.rds")
if (file.exists(ensg_cache)) {
  s2e <- readRDS(ensg_cache)
} else {
  gtf <- file.path(base, "data/ref/gencode.v44.annotation.gtf.gz")
  if (!file.exists(gtf)) stop("缺 ", gtf, " —— 请先下载 GENCODE 注释")
  cat("解析 GENCODE ...\n")
  gt <- fread(gtf, header = FALSE, skip = 3, sep = "\t",
              select = c(3, 9), col.names = c("type", "attr"), showProgress = FALSE)
  gt <- gt[type == "gene"]
  s2e <- data.table(
    gene_symbol = sub('^.*gene_name "([^"]+)".*$', "\\1", gt$attr),
    ensg = sub("\\.[0-9]+$", "", sub('^.*gene_id "([^"]+)".*$', "\\1", gt$attr))
  )
  s2e <- unique(s2e)
  saveRDS(s2e, ensg_cache)
  rm(gt); invisible(gc())
}
cand <- s2e[gene_symbol %in% genes]
cand <- unique(cand, by = "gene_symbol")  # 同名多 ENSG 取其一
cat("匹配到 ENSG:", nrow(cand), "/", length(genes), "\n")
missing <- setdiff(genes, cand$gene_symbol)
if (length(missing)) cat("无 ENSG（跳过）:", paste(head(missing, 10), collapse = ", "),
                        if (length(missing) > 10) "...\n" else "\n")

## 3. 逐基因：cis 工具变量 + 结局提取 + harmonise + MR
run_outcome <- function(cand, outcome_id, outcome_label) {
  rows <- list()
  for (i in seq_len(nrow(cand))) {
    g <- cand$gene_symbol[i]; ensg <- cand$ensg[i]
    eq_id <- paste0("eqtl-a-", ensg)
    message(sprintf("[%d/%d] %s (%s)", i, nrow(cand), g, eq_id))
    exp_raw <- tryCatch(tophits(eq_id, pval = 1e-5), error = function(e) NULL)
    if (is.null(exp_raw) || nrow(exp_raw) == 0) {
      message("  无工具变量，跳过"); next
    }
    # 组装暴露
    exp_dat <- format_data(data.frame(
      SNP = exp_raw$rsid, beta = exp_raw$beta, se = exp_raw$se,
      pval = exp_raw$p, effect_allele = exp_raw$ea, other_allele = exp_raw$nea,
      eaf = exp_raw$eaf, samplesize = exp_raw$n,
      Phenotype = g, id = eq_id, stringsAsFactors = FALSE
    ), type = "exposure", min_pval = 1e-300)
    if (is.null(exp_dat) || nrow(exp_dat) == 0) { message("  暴露格式化失败"); next }
    # 去连锁（r2 < 0.01，OpenGWAS LD API）
    exp_dat <- tryCatch(clump_data(exp_dat, clump_r2 = 0.01),
                        error = function(e) { message("  clump 失败，用原始 tophits"); exp_dat })
    out_dat <- tryCatch(extract_outcome_data(exp_dat$SNP, outcomes = outcome_id),
                        error = function(e) { message("  结局提取失败: ", conditionMessage(e)); NULL })
    if (is.null(out_dat) || nrow(out_dat) == 0) next
    dat <- tryCatch(harmonise_data(exp_dat, out_dat, action = 2), error = function(e) NULL)
    if (is.null(dat) || nrow(dat) == 0) next
    nsnp <- length(unique(dat$SNP))
    methods <- if (nsnp == 1) "mr_wald_ratio" else
      c("mr_ivw", "mr_weighted_median", "mr_weighted_mode", "mr_egger_regression")
    methods <- methods[methods != "mr_egger_regression" | nsnp >= 3]
    mr_res <- tryCatch(mr(dat, method_list = methods), error = function(e) NULL)
    if (is.null(mr_res) || nrow(mr_res) == 0) next
    mr_res$gene_symbol <- g
    mr_res$z_l1 <- meta$z[match(g, meta$gene_symbol)]
    # 敏感性：Egger 截距 + MR-PRESSO（nsnp>=3）
    if (nsnp >= 3) {
      eg <- tryCatch(mr_pleiotropy_test(dat), error = function(e) NULL)
      if (!is.null(eg)) {
        mr_res$egger_p <- eg$pval[eg$method == "MR Egger"][1]
      }
      if (nsnp >= 5) {
        pr <- tryCatch(run_mr_presso(dat), error = function(e) NULL)
        if (!is.null(pr)) {
          mp <- pr[["Main MR results"]]
          mr_res$presso_p <- mp$`P-value`[mp$`MR Analysis` == "Global test"]
        }
      }
    }
    rows[[length(rows) + 1]] <- as.data.frame(mr_res)
  }
  if (length(rows) == 0) return(NULL)
  rbindlist(rows, fill = TRUE)
}

cat("\n--- 结局 1: 父母长寿 (ebi-a-GCST006699) ---\n")
mr_lon <- run_outcome(cand, "ebi-a-GCST006699", "longevity")
cat("\n--- 结局 2: 阿尔茨海默病 (ieu-a-297) ---\n")
mr_ad <- run_outcome(cand, "ieu-a-297", "AD")

## 4. 汇总输出
fmt <- function(df, label) {
  if (is.null(df)) return(NULL)
  df <- as.data.table(df)
  keep <- df[method %in% c("Wald ratio", "Inverse variance weighted")]
  keep[, `:=`(outcome_label = label, fdr = p.adjust(pval, "BH"))]
  setorder(keep, pval)
  keep[]
}
if (!is.null(mr_lon)) fwrite(fmt(mr_lon, "parental_longevity"), file.path(res_dir, "mr_longevity.csv"))
if (!is.null(mr_ad))  fwrite(fmt(mr_ad, "alzheimer"), file.path(res_dir, "mr_ad.csv"))

cat("\n=== 完成 ===\n")
if (!is.null(mr_lon)) {
  cat("\n长寿 MR（主方法 Wald/IVW）top:\n")
  print(head(fmt(mr_lon, "longevity")[, .(gene_symbol, nsnp, b, se, pval, fdr, z_l1)], 15))
}
if (!is.null(mr_ad)) {
  cat("\nAD MR（主方法 Wald/IVW）top:\n")
  print(head(fmt(mr_ad, "AD")[, .(gene_symbol, nsnp, b, se, pval, fdr, z_l1)], 15))
}
