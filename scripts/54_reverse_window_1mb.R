# 54_reverse_window_1mb.R — 五期: 反向因果窗口检查, cis 窗口统一为基因域 ±1 Mb（审稿 P2 修订）
# 窗口: chr3:149252615-151366454 (GRCh37; SELENOT eQTL 域 150252615-150366454 ± 1 Mb)
# 结局 (本地全统计): GCST006699, GCST008598, Timmers
# 输出: results/reverse_window_check_1mb.csv
suppressMessages(library(data.table))
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
ref_dir <- file.path(base, "data/ref")
setwd(base)

LO <- 149252615; HI <- 151366454
OUT <- file.path(res_dir, "reverse_window_check_1mb.csv")
cat("=== 54_reverse_window_1mb.R (chr3:", LO, "-", HI, ") ===\n")

rv <- list()

## GCST006699 (母亲 age at death)
cat("扫描 GCST006699...\n")
g1 <- fread(file.path(ref_dir, "GCST006699_9547759.gz"), showProgress = FALSE,
            select = c("CHR", "BP", "P_BOLT_LMM"))
g1 <- g1[CHR == 3 & BP >= LO & BP <= HI]
rv[[length(rv)+1]] <- data.table(outcome = "GCST006699_mothers_age_at_death",
  n_in_window = nrow(g1), min_p = signif(min(g1$P_BOLT_LMM), 3),
  n_lt5e8 = sum(g1$P_BOLT_LMM < 5e-8))
rm(g1); invisible(gc())

## GCST008598 (90th percentile survival)
cat("扫描 GCST008598...\n")
g2 <- fread(file.path(ref_dir, "GCST008598_Results_90th_percentile.txt.gz"), showProgress = FALSE,
            select = c("Chr", "Position", "P-value"))
g2 <- g2[Chr == 3 & Position >= LO & Position <= HI]
rv[[length(rv)+1]] <- data.table(outcome = "GCST008598_survival_90th",
  n_in_window = nrow(g2), min_p = signif(min(g2[["P-value"]]), 3),
  n_lt5e8 = sum(g2[["P-value"]] < 5e-8))
rm(g2); invisible(gc())

## Timmers
cat("扫描 Timmers...\n")
t1 <- fread(file.path(ref_dir, "lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz"), showProgress = FALSE,
            select = c("chr", "pos", "p"))
t1 <- t1[chr == 3 & pos >= LO & pos <= HI & !is.na(p)]
rv[[length(rv)+1]] <- data.table(outcome = "timmers_parental_survival",
  n_in_window = nrow(t1), min_p = signif(min(t1$p), 3),
  n_lt5e8 = sum(t1$p < 5e-8))
rm(t1); invisible(gc())

rw <- rbindlist(rv)
fwrite(rw, OUT)
cat("\n=== 反向因果窗口检查 (±1 Mb) ===\n"); print(rw)
cat("=== DONE ===\n")
