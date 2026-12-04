# 62_p0_round6_checks.R — 第六轮审稿 P0 计算
# A. M1: ATP2B1 coloc 窗口 (coloc 实际所用 = cand30.raw ATP2B1 SNP 域) 结局信号扫描
#    GCST008598 (coloc 实际结局) + GCST006699 (benchmark MR 结局)
# B. M7: SELENOT screen 窗口 (epi TSS±50kb) top SNP 与三个 MR lead 的同一性
# C. M3: 三个 lead + screen top SNP 成对 LD r² (1000G EUR, plink)
# D. M9: 功率充足 (MDE < |observed b|) 子集的方向一致性计数
suppressMessages({ library(data.table) })
base <- "d:/code/bioinformatics/life/sl"
res <- file.path(base, "results"); ref <- file.path(base, "data/ref")
cat("=== 62_p0_round6_checks.R ===\n")

## ---------- A. ATP2B1 coloc 窗口扫描 ----------
exp <- fread(file.path(res, "coloc_tmp", "cand30.raw"))
setnames(exp, c("ProbeID", "SNP", "Chr", "A1", "A2", "b", "SE", "p"))
e <- exp[ProbeID == "ENSG00000070961"]
esi <- readRDS(file.path(res, "esi_rsid_map.rds"))
e <- merge(e, esi[, .(rsid, key, eaf)], by.x = "SNP", by.y = "rsid", all.x = TRUE)
e <- e[!is.na(key)]
e[, chr := as.integer(sub(":.*", "", key))]
e[, pos := as.numeric(sub(".*:", "", key))]
wlo <- min(e$pos); whi <- max(e$pos)
cat("ATP2B1 coloc window: chr12:", wlo, "-", whi, "  snps:", nrow(e), "\n")

o2 <- fread(file.path(ref, "GCST008598_Results_90th_percentile.txt.gz"), showProgress = FALSE,
            select = c("Chr", "Position", "SNP", "Beta", "SE", "P-value", "Effective_N"))
setnames(o2, c("chr", "pos", "snp", "b", "se", "p", "n"))
a2 <- o2[chr == 12 & pos >= wlo & pos <= whi & !is.na(p)]
cat("GCST008598 window snps:", nrow(a2), " minp:", signif(min(a2$p), 3),
    " n<5e-8:", sum(a2$p < 5e-8), " n<1e-5:", sum(a2$p < 1e-5), "\n")
print(head(a2[order(p)][, .(pos, snp, b, se, p)], 5))

o1 <- fread(file.path(ref, "GCST006699_9547759.gz"), showProgress = FALSE,
            select = c("SNP", "CHR", "BP", "BETA", "SE", "P_BOLT_LMM"))
setnames(o1, c("snp", "chr", "pos", "b", "se", "p"))
a1 <- o1[chr == 12 & pos >= wlo & pos <= whi & !is.na(p)]
cat("GCST006699 window snps:", nrow(a1), " minp:", signif(min(a1$p), 3),
    " n<5e-8:", sum(a1$p < 5e-8), " n<1e-5:", sum(a1$p < 1e-5), "\n")
print(head(a1[order(p)][, .(pos, snp, b, se, p)], 5))

fwrite(data.table(
  window = paste0("chr12:", wlo, "-", whi), n_snp_coloc = nrow(e),
  gcst008598_n = nrow(a2), gcst008598_minp = min(a2$p),
  gcst008598_n_5e8 = sum(a2$p < 5e-8), gcst008598_n_1e5 = sum(a2$p < 1e-5),
  gcst006699_n = nrow(a1), gcst006699_minp = min(a1$p),
  gcst006699_n_5e8 = sum(a1$p < 5e-8), gcst006699_n_1e5 = sum(a1$p < 1e-5)),
  file.path(res, "atp2b1_coloc_window_scan.csv"))
top <- rbind(a2[order(p)][1:5, .(outcome = "GCST008598_90th", pos, snp, b, se, p)],
             a1[order(p)][1:5, .(outcome = "GCST006699_mothers", pos, snp, b, se, p)])
fwrite(top, file.path(res, "atp2b1_coloc_window_topsnps.csv"))
cat("rs17192551 outcome p — GCST008598:", a2[snp == "rs17192551"]$p,
    "  GCST006699:", a1[snp == "rs17192551"]$p, "\n")

## ---------- B. SELENOT screen 窗口 top SNP ----------
epi <- fread(file.path(ref, "smr_besd",
  "cis-eQTLs-full_eQTLGen_AF_incl_nr_formatted_20191212.new.txt_besd-dense.epi"), header = TRUE)
setnames(epi, 1:4, c("chr", "ensg", "bp_from", "bp_to"))
sel <- epi[ensg == "ENSG00000198843" & chr == 3]
tss <- round((sel$bp_from + sel$bp_to) / 2)
cat("SELENOT epi:", paste(sel), "  TSS(mid):", tss, "\n")
w <- 50000L
sw <- o2[chr == 3 & pos >= tss - w & pos <= tss + w & !is.na(p)]
cat("screen 窗口 (TSS±50kb) GCST008598 snps:", nrow(sw),
    " minp:", signif(min(sw$p), 3), " mean(-log10p):", signif(mean(-log10(sw$p)), 4), "\n")
sw_top <- sw[order(p)][1:10]
sw_top[, lp := -log10(p)]
print(sw_top[, .(pos, snp, b, se, p, lp)])
leads <- data.table(snp = c("rs113159855", "rs2049227", "rs10935815"),
                    pos = c(150271287, 150346471, 150364102))
leads[, in_screen_window := pos >= tss - w & pos <= tss + w]
lp_lead <- sw[snp %in% leads$snp][, .(snp, b_lead_out = b, p_lead_out = p)]
cat("lead 在 screen 窗口内的 GCST008598 p:\n"); print(lp_lead)
fwrite(cbind(leads, lp_lead[leads, on = "snp"][, .(b_lead_out, p_lead_out)]),
       file.path(res, "selenot_screen_window_leads.csv"))
fwrite(sw_top[, .(pos, snp, b, se, p)], file.path(res, "selenot_screen_window_topsnps.csv"))

## ---------- C. LD (1000G EUR chr3) ----------
snps <- unique(c(leads$snp, sw_top$snp[1:3]))
writeLines(snps, file.path(res, "round6_ld_snps.txt"))
plink <- file.path(base, "tools", "plink", "plink.exe")
bfile <- file.path(ref, "1000G_Phase3_plinkfiles", "1000G_EUR_Phase3_plink", "1000G.EUR.QC.3")
ldout <- file.path(res, "round6_lead_ld_chr3")
cmd <- sprintf('"%s" --bfile "%s" --extract "%s" --r2 --ld-window-kb 300 --ld-window 999999 --ld-window-r2 0 --out "%s"',
               plink, bfile, file.path(res, "round6_ld_snps.txt"), ldout)
cat("PLINK CMD:", cmd, "\n")
system(cmd)
ldf <- paste0(ldout, ".ld")
if (file.exists(ldf)) {
  ld <- fread(ldf)
  cat("\n=== LD r² (1000G EUR) ===\n"); print(ld[order(-R2)])
  fwrite(ld, file.path(res, "round6_lead_ld_pairs.csv"))
} else cat("!! plink .ld 未生成, 检查 log\n")

## ---------- D. M9 功率充足子集 ----------
mde <- fread(file.path(res, "si_table_s6_mde.csv"))
core <- fread(file.path(res, "mr_core_ldpruned.csv"))
cs <- core[gene_symbol == "SELENOT"][, .(outcome, region, b, se, pval, fdr)]
d <- mde[cs, on = .(outcome, region), nomatch = 0L]
stopifnot(nrow(d) == 18)
protective_outcomes <- c("timmers_lifespan", "mothers_lifespan", "survival_90th")
d[, protective := fifelse(outcome %in% protective_outcomes, b > 0, b < 0)]
d[, ratio_mde_absb := mde_80 / abs(b)]
d[, informative := ratio_mde_absb < 1]
d[, nominal := pval < 0.05]
setorder(d, -protective, ratio_mde_absb)
cat("\n=== 18 轴: 方向 × 功率 ===\n")
print(d[, .(outcome, region, b = signif(b, 3), pval = signif(pval, 3),
            mde_80 = signif(mde_80, 3), ratio = signif(ratio_mde_absb, 3),
            protective, informative)], digits = 3)
cat("protective count:", sum(d$protective), "/18\n")
cat("protective & informative (MDE<|b|):", sum(d$protective & d$informative), "\n")
cat("protective & ratio<1.1:", sum(d$protective & d$ratio_mde_absb < 1.1), "\n")
cat("protective & ratio<1.25:", sum(d$protective & d$ratio_mde_absb < 1.25), "\n")
cat("informative & nominal:", sum(d$informative & d$nominal), "\n")
fwrite(d, file.path(res, "round6_power_informed_signcount.csv"))
cat("=== DONE 62 ===\n")
