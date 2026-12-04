# 08_mr_local_outcome.R — 本地 GCST008598 长寿结局（Deelen 2019, 存活>90th 百分位）
# 结局: data/ref/GCST008598_Results_90th_percentile.txt.gz
#       (SNP Chr Position EA NEA EAF Beta SE P-value Effective_N)
# 暴露: eqtl-a cis-eQTL（OpenGWAS tophits），基因集 = meta top-300 ∪ WGCNA hubs
# 与 05/05b 的 ebi-a-GCST006699（母亲去世年龄）互为敏感性/独立结局
# 输出: results/mr_deelen_longevity.csv
#
# 注意: 需等 05/05b 跑完（OpenGWAS API 空闲）再启动

suppressMessages({
  library(ieugwasr)
  library(TwoSampleMR)
  library(data.table)
})

base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
ref_dir <- file.path(base, "data/ref")
setwd(base)
gz_path <- file.path(ref_dir, "GCST008598_Results_90th_percentile.txt.gz")
if (!file.exists(gz_path)) stop("缺 ", gz_path)

cat("=== 08_mr_local_outcome.R ===\n")

## 1. 基因集: meta top-300 ∪ hubs
meta <- fread(file.path(res_dir, "DEG_GSE11882_meta_crossregion.csv"))
meta <- meta[!grepl("///", gene_symbol)]
meta <- meta[!grepl("^(HLA|MT-|IG|LINC)", gene_symbol)]
meta <- meta[order(fdr_meta)]
hubs <- fread(file.path(res_dir, "wgcna_hubs.csv"))
genes <- unique(c(head(meta$gene_symbol, 300), hubs$gene))
cat("基因集:", length(genes), "（meta300 ∪ hubs）\n")

## 2. symbol -> ENSG（GENCODE）
gtf <- file.path(ref_dir, "gencode.v44.annotation.gtf.gz")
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
cand <- cand[!grepl("^ENSG0000", ensg) | TRUE]  # 全保留
cat("匹配到 ENSG:", nrow(cand), "/", length(genes), "\n")

## 3. 本地长寿结局（一次性读入内存）
cat("读取 GCST008598 ...\n")
out_all <- fread(gz_path, showProgress = FALSE)
cat("结局 SNP 数:", nrow(out_all), "\n")
out_all[, key := paste0(Chr, ":", Position)]
out_base <- data.frame(
  SNP = out_all$SNP,
  key = out_all$key,
  beta = out_all$Beta,
  se = out_all$SE,
  pval = out_all$`P-value`,
  effect_allele = toupper(out_all$EA),
  other_allele = toupper(out_all$NEA),
  eaf = out_all$EAF,
  samplesize = out_all$Effective_N,
  Phenotype = "survival_90th_percentile",
  id = "GCST008598",
  stringsAsFactors = FALSE
)
rm(out_all); invisible(gc())

## 3b. rsID -> chr:pos 映射（GCST008598 用 chr:position 标识，暴露端是 rsID）
vmap_cache <- file.path(res_dir, "rsid_chrpos_map.rds")
if (file.exists(vmap_cache)) {
  vmap <- readRDS(vmap_cache)
} else {
  cache_dir <- file.path(res_dir, "eqtl_cache")
  cache_files <- list.files(cache_dir, pattern = "\\.rds$", full.names = TRUE)
  all_snps <- unique(unlist(lapply(cache_files, function(f) readRDS(f)$SNP)))
  cat("缓存暴露 SNP:", length(all_snps), "（来自", length(cache_files), "个缓存）\n")
  chunks <- split(all_snps, ceiling(seq_along(all_snps) / 100))
  vmap_list <- lapply(chunks, function(ch) tryCatch(
    variants_rsid(ch), error = function(e) NULL))
  vmap_list <- Filter(Negate(is.null), vmap_list)
  vmap <- if (length(vmap_list)) rbindlist(lapply(vmap_list, as.data.table)) else NULL
  if (is.null(vmap)) stop("variants_rsid 全部失败，无法映射 rsID->chr:pos")
  vmap <- unique(vmap[, .(rsid = name, key = paste0(chr, ":", pos))])
  saveRDS(vmap, vmap_cache)
}
cat("映射成功:", nrow(vmap), "条 rsid->chr:pos\n")
n_overlap <- sum(vmap$key %in% out_base$key)
cat("结局重叠 SNP:", n_overlap, "（若为 0 需检查基因组 build）\n")

## 4. 逐基因 MR
rows <- list()
for (i in seq_len(nrow(cand))) {
  g <- cand$gene_symbol[i]; ensg <- cand$ensg[i]
  eq_id <- paste0("eqtl-a-", ensg)
  message(sprintf("[%d/%d] %s (%s)", i, nrow(cand), g, eq_id))
  # 暴露缓存（与 05b 同机制）
  cache_f <- file.path(res_dir, "eqtl_cache", paste0(ensg, ".rds"))
  exp_dat <- tryCatch(readRDS(cache_f), error = function(e) NULL)
  if (is.null(exp_dat)) {
    exp_raw <- tryCatch(tophits(eq_id, pval = 1e-5), error = function(e) NULL)
    if (is.null(exp_raw) || nrow(exp_raw) == 0) { message("  无工具变量"); next }
    exp_dat <- format_data(data.frame(
      SNP = exp_raw$rsid, beta = exp_raw$beta, se = exp_raw$se,
      pval = exp_raw$p, effect_allele = exp_raw$ea, other_allele = exp_raw$nea,
      eaf = exp_raw$eaf, samplesize = exp_raw$n,
      Phenotype = g, id = eq_id, stringsAsFactors = FALSE
    ), type = "exposure", min_pval = 1e-300)
    if (is.null(exp_dat) || nrow(exp_dat) == 0) next
    exp_dat <- tryCatch(clump_data(exp_dat, clump_r2 = 0.01), error = function(e) exp_dat)
    dir.create(dirname(cache_f), showWarnings = FALSE)
    saveRDS(exp_dat, cache_f)
  } else message("  使用缓存暴露")
  miss <- setdiff(exp_dat$SNP, vmap$rsid)
  if (length(miss)) {
    nv <- tryCatch(variants_rsid(miss), error = function(e) NULL)
    if (!is.null(nv) && nrow(nv) > 0) {
      nv <- as.data.table(nv)
      vmap <- rbind(vmap, unique(nv[, .(rsid = name, key = paste0(chr, ":", pos))]))
    }
  }
  keys <- vmap$key[match(exp_dat$SNP, vmap$rsid)]
  keys <- keys[!is.na(keys)]
  out_sub <- as.data.table(out_base[out_base$key %in% keys, ])
  if (nrow(out_sub) > 0) {
    # 关键: 结局 SNP 名换回 rsID，否则 harmonise 按 SNP 名连接恒为空
    out_sub[, SNP := vmap$rsid[match(key, vmap$key)]]
    out_sub <- unique(out_sub, by = "SNP")
  }
  out_dat <- if (nrow(out_sub) == 0) NULL else tryCatch(
    format_data(as.data.frame(out_sub[, -"key"]), type = "outcome"),
    error = function(e) { message("  结局格式化失败: ", conditionMessage(e)); NULL })
  if (is.null(out_dat) || nrow(out_dat) == 0) { message("  结局无重叠 SNP"); next }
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
  mr_res$z_l1 <- meta$z[match(g, meta$gene_symbol)]
  if (nsnp >= 3) {
    eg <- tryCatch(mr_pleiotropy_test(dat), error = function(e) NULL)
    if (!is.null(eg)) mr_res$egger_p <- eg$pval[eg$method == "MR Egger"][1]
  }
  rows[[length(rows) + 1]] <- as.data.frame(mr_res)
}
mr_res <- if (length(rows)) rbindlist(rows, fill = TRUE) else NULL
if (!is.null(mr_res)) {
  keep <- mr_res[method %in% c("Wald ratio", "Inverse variance weighted")]
  keep[, fdr := p.adjust(pval, "BH")]
  setorder(keep, pval)
  fwrite(keep, file.path(res_dir, "mr_deelen_longevity.csv"))
  cat("\n=== GCST008598 长寿 MR top15 ===\n")
  print(head(keep[, .(gene_symbol, wgcna_module, nsnp, b, se, pval, fdr)], 15))
} else cat("\n无任何结果\n")
