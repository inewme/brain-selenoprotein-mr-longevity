# 41_robustness_steiger.R — SELENOT 稳健性增补层
# (1) weighted mode + (RAPS 如可用) 补充估计量, 4 个结局族 × SELENOT 3 核心脑区
# (2) Steiger 方向性检验 (get_r_from_pn + steiger_directionality_factor)
# (3) 反向因果窗口检查: 结局 GWAS 全统计在 SELENOT cis 窗口 (chr3:149.0-152.2Mb b37) 的最小 p
# 输出: results/robustness_selenot.csv, results/reverse_window_check.csv
suppressMessages({ library(data.table); library(TwoSampleMR); library(ieugwasr) })
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results"); ref_dir <- file.path(base, "data/ref")
setwd(base)
cat("=== 41_robustness_steiger.R ===\n")

REGIONS <- c("Brain_Frontal_Cortex_BA9", "Brain_Cerebellum", "Brain_Cerebellar_Hemisphere")
GTEx_N <- c(Brain_Frontal_Cortex_BA9 = 209, Brain_Cerebellum = 209,
            Brain_Cerebellar_Hemisphere = 175, Brain_Cortex = 205,
            Brain_Amygdala = 129, Brain_Anterior_cingulate_cortex_BA24 = 147,
            Brain_Caudate_basal_ganglia = 194, Brain_Hippocampus = 187,
            Brain_Hypothalamus = 197, Brain_Nucleus_accumbens_basal_ganglia = 196,
            Brain_Putamen_basal_ganglia = 177, "Brain_Spinal_cord_cervical_c-1" = 152,
            Brain_Substantia_nigra = 110)

iv <- fread(file.path(res_dir, "gtex_signif_iv_b37.csv"))
iv <- iv[gene_symbol == "SELENOT" & region %in% REGIONS]
cat("SELENOT 核心区 IV 行:", nrow(iv), "\n")

## rsid 缓存
RS_CSV <- file.path(res_dir, "iv_key2rsid.csv")
if (file.exists(RS_CSV)) { k2r <- fread(RS_CSV) } else {
  chunks <- split(unique(iv$key37), ceiling(seq_along(unique(iv$key37)) / 500)); k2r <- list()
  for (ck in chunks) { r <- tryCatch(variants_chrpos(ck), error = function(e) NULL)
    if (!is.null(r) && nrow(r) > 0) { r <- as.data.table(r); k2r[[length(k2r)+1]] <- r[, .(key = paste0(chr,":",pos), rsid = name)] }
    Sys.sleep(1) }
  k2r <- unique(rbindlist(k2r, fill = TRUE)); fwrite(k2r, RS_CSV) }
iv[, rsid := k2r$rsid[match(key37, k2r$key)]]
iv_rs <- iv[!is.na(rsid)][!duplicated(paste0(region, "_", rsid))]
cat("带 rsid:", nrow(iv_rs), "\n")

## 结局数据: 2 本地 + 3 OpenGWAS
cat("读取 GCST008598 (SELENOT IV 行)...\n")
o8 <- fread(file.path(ref_dir, "GCST008598_Results_90th_percentile.txt.gz"), showProgress = FALSE,
            select = c("Chr","Position","SNP","EA","NEA","Beta","SE","P-value","EAF","Effective_N"))
setnames(o8, c("chr","pos","SNP","EA","NEA","Beta","SE","P-value","EAF","Effective_N"))
o8 <- o8[paste0(chr,":",pos) %in% iv_rs$key37]; o8 <- o8[!duplicated(SNP)]
cat("覆盖:", nrow(o8), "\n")
cat("读取 Timmers IV 行 (41b 预提取)...\n")
oc_tim <- fread(file.path(res_dir, "coloc_tmp", "timmers_iv_rows.tsv"), showProgress = FALSE)
oc_tim[, key := paste0(chr, ":", pos)]
cat("覆盖:", nrow(oc_tim), "\n")

OGWAS <- c(mothers_lifespan = "ebi-a-GCST006699", combined_attained = "ebi-a-GCST006700",
           father_attained = "ebi-a-GCST006701", mother_attained = "ebi-a-GCST006696")
odats <- lapply(names(OGWAS), function(nm) {
  d <- tryCatch(as.data.table(extract_outcome_data(snps = unique(iv_rs$rsid), outcomes = OGWAS[[nm]], proxies = FALSE)),
                error = function(e) { cat("提取失败", nm, "\n"); NULL })
  if (!is.null(d)) cat(nm, "行数:", nrow(d), "\n"); list(nm = nm, id = OGWAS[[nm]], dat = d) })
odats <- Filter(function(x) !is.null(x$dat) && nrow(x$dat) > 0, odats)

## harmonise + 估计量 + Steiger
GTEx_TYPE <- "quant"
build_dat <- function(ex, odf, olabel) {
  e <- data.frame(SNP = ex$rsid, beta = ex$slope, se = ex$slope_se,
                  effect_allele = ex$alt, other_allele = ex$ref, pval = ex$pval_nominal,
                  eaf = pmin(ex$maf, 0.5), samplesize = GTEx_N[ex$region[1]],
                  Phenotype = ex$gene_symbol, id = paste0(ex$region[1], "_", ex$ensg[1]),
                  stringsAsFactors = FALSE)
  e <- format_data(e, type = "exposure", min_pval = 1e-300)
  dat <- tryCatch(harmonise_data(e, odf, action = 2), error = function(e) NULL)
  if (is.null(dat) || nrow(dat) < 3) return(NULL)
  dat
}

add_steiger <- function(dat, otype, s = NA_real_) {
  dat <- dat[!is.na(dat$pval.exposure) & !is.na(dat$pval.outcome) & !is.na(dat$eaf.exposure) & !is.na(dat$eaf.outcome), ]
  if (nrow(dat) < 3) return(c(NA_real_, NA_real_))
  pick_n <- function(cols) {
    for (cn in cols) if (cn %in% names(dat) && !all(is.na(dat[[cn]]))) return(dat[[cn]])
    rep(NA_real_, nrow(dat))
  }
  ne <- pick_n(c("n.exposure", "samplesize.exposure"))
  no <- pick_n(c("n.outcome", "samplesize.outcome"))
  # directionality_test 内部用 n.exposure / n.outcome — 从 samplesize 复制
  if (!"n.exposure" %in% names(dat)) dat$n.exposure <- ne
  if (!"n.outcome" %in% names(dat)) dat$n.outcome <- no
  st <- tryCatch(directionality_test(dat), error = function(e) NULL)
  if (!is.null(st) && nrow(st) > 0)
    return(c(st$steiger_pval, ifelse(isTRUE(st$correct_causal_direction), 1, 0)))
  c(NA_real_, NA_real_)
}

rows <- list()
run_one <- function(ex, odf, olabel, otype, s = NA_real_) {
  dat <- build_dat(ex, odf, olabel); if (is.null(dat)) return(NULL)
  nsnp <- length(unique(dat$SNP))
  methods <- c("mr_ivw", "mr_weighted_median", "mr_egger_regression",
               "mr_weighted_mode", if ("mr_raps" %in% rownames(installed.packages())) "mr_raps")
  r <- tryCatch(mr(dat, method_list = methods), error = function(e) NULL)
  if (is.null(r)) return(NULL)
  r$nsnp <- nsnp; r$outcome <- olabel
  # LOO max delta (IVW) — 本版 mr_leaveoneout 输出列: SNP, b, se, p (无 method 列)
  r$loo_max_delta <- NA_real_
  loo <- tryCatch(mr_leaveoneout(dat), error = function(e) NULL)
  if (!is.null(loo) && nrow(loo) > 0 && all(c("b", "SNP") %in% names(loo))) {
    ivw_b <- r$b[r$method == "Inverse variance weighted"]
    if (length(ivw_b) == 1 && !is.na(ivw_b)) {
      d <- abs(loo$b[!is.na(loo$SNP) & loo$SNP != "All"] - ivw_b)
      if (length(d) > 0) r$loo_max_delta <- max(d)
    }
  }
  sf <- add_steiger(dat, otype, s)
  r$steiger_pval <- sf[1]; r$steiger_dir <- sf[2]
  r
}

# 本地 GCST008598 (cc)
odf8 <- data.frame(SNP = o8$SNP, beta = o8$Beta, se = o8$SE, effect_allele = toupper(o8$EA),
                   other_allele = toupper(o8$NEA), eaf = o8$EAF, samplesize = o8$Effective_N,
                   Phenotype = "survival_90th", id = "survival_90th", stringsAsFactors = FALSE)
odf8 <- format_data(odf8, type = "outcome")
for (reg in REGIONS) {
  ex <- iv_rs[region == reg]
  r <- run_one(ex, odf8, "survival_90th", "cc", s = 11262 / (11262 + 25483))
  if (!is.null(r)) { r$gene_symbol <- "SELENOT"; r$ensg <- ex$ensg[1]; r$region <- reg; rows[[length(rows)+1]] <- r }
}
# 本地 Timmers (quant) — 直接用预提取行, rsid 为 SNP 名
odfT <- data.frame(SNP = oc_tim$rsid, beta = oc_tim$beta1, se = oc_tim$se,
                   effect_allele = toupper(oc_tim$a1), other_allele = toupper(oc_tim$a0),
                   eaf = oc_tim$freq1, samplesize = oc_tim$n,
                   Phenotype = "timmers_lifespan", id = "timmers_lifespan", stringsAsFactors = FALSE)
odfT <- odfT[!is.na(odfT$SNP) & !is.na(odfT$beta) & !is.na(odfT$se), ]
odfT <- format_data(odfT, type = "outcome")
for (reg in REGIONS) {
  ex <- iv_rs[region == reg]
  r <- run_one(ex, odfT, "timmers_lifespan", "quant")
  if (!is.null(r)) { r$gene_symbol <- "SELENOT"; r$ensg <- ex$ensg[1]; r$region <- reg; rows[[length(rows)+1]] <- r }
}
# OpenGWAS
for (od in odats) {
  for (reg in REGIONS) {
    ex <- iv_rs[region == reg]
    r <- tryCatch(run_one(ex, data.frame(od$dat), od$nm, "quant"), error = function(e) NULL)
    if (!is.null(r)) { r$gene_symbol <- "SELENOT"; r$ensg <- ex$ensg[1]; r$region <- reg; rows[[length(rows)+1]] <- r }
  }
}
rb <- rbindlist(rows, fill = TRUE)
if (!"loo_max_delta" %in% names(rb)) rb$loo_max_delta <- NA_real_
if (!"steiger_pval" %in% names(rb)) rb$steiger_pval <- NA_real_
if (!"steiger_dir" %in% names(rb)) rb$steiger_dir <- NA_real_
out <- rb[, .(gene_symbol, region, outcome, method, nsnp, b, se, pval,
              loo_max_delta = signif(loo_max_delta, 3),
              steiger_pval = signif(steiger_pval, 3), steiger_dir)]
setorder(out, outcome, region, pval)
fwrite(out, file.path(res_dir, "robustness_selenot.csv"))
cat("\n=== 稳健性结果 (SELENOT) ===\n")
print(out, digits = 3)

## 反向因果窗口检查（本地全统计; Timmers 用 41b 预提取的窗口统计）
WIN <- function(dt, chr, pos, plo) data.table(outcome = plo, n_in_window = nrow(dt),
  min_p = signif(min(dt[[plo]]), 3), n_lt5e8 = sum(dt[[plo]] < 5e-8))
rv <- list()
rv[[length(rv)+1]] <- fread(file.path(res_dir, "coloc_tmp", "timmers_window_stats.csv"))[1]
g2 <- fread(file.path(ref_dir, "GCST008598_Results_90th_percentile.txt.gz"), showProgress = FALSE,
            select = c("Chr","Position","P-value"))
g2 <- g2[Chr == 3 & Position >= 149000000 & Position <= 152200000]
rv[[length(rv)+1]] <- data.table(outcome = "GCST008598_survival_90th", n_in_window = nrow(g2),
  min_p = signif(min(g2$`P-value`), 3), n_lt5e8 = sum(g2$`P-value` < 5e-8))
rw <- rbindlist(rv)
fwrite(rw, file.path(res_dir, "reverse_window_check.csv"))
cat("\n=== 反向窗口检查 ===\n"); print(rw)
cat("=== DONE ===\n")
