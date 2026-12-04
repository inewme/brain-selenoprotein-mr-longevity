# 57_si_tables_review2.R — 第二轮审稿 SI 表生成（N1/N2/N3 配套）
# 输出:
#   results/si_table_s4_tool_details.csv  主工具逐 IV 明细 (N2④): eQTL 端 + 结局端 + Wald + F-stat + Steiger
#   results/si_table_s5_anchor.csv        锚点 SNP rs4420638 原始输出 (N1)
#   results/si_table_s6_mde.csv           功效边界 MDE (N3): 80% power, 双侧 alpha=0.05, MDE = 2.8 x SE
#   results/si_table_s7_phewas_pruned.csv pruned 单 SNP 口径表型扫描 (N2②③): AD/认知/教育/BMI/T2D
# 措辞约束: 全部 nominal, 不作"确证"
suppressMessages({
  library(data.table); library(TwoSampleMR)
})
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
ref_dir <- file.path(base, "data/ref")
setwd(base)

LEADS <- data.table(
  region = c("Brain_Frontal_Cortex_BA9", "Brain_Cerebellum", "Brain_Cerebellar_Hemisphere"),
  rsid   = c("rs113159855", "rs2049227", "rs10935815"))

## ---------- 1. eQTL 端 (GTEx 剪枝表, slope 对 alt 等位) ----------
iv <- fread(file.path(res_dir, "gtex_signif_iv_b37_ldpruned.csv"))
eqtl <- iv[gene_symbol == "SELENOT" & rsid %in% LEADS$rsid]
eqtl <- merge(eqtl, LEADS, by = c("region", "rsid"))  # 校验脑区-rsid 对应
stopifnot(nrow(eqtl) == 3)
eqtl[, f_stat := (slope / slope_se)^2]

# ## ---------- 2-4 已重构: S4 以 52/53 harmonised 明细为主表 (见下方), 免去 Timmers/90th 大文件独立读取 ----------
s4 <- data.table()
# 权威修正: 若 52/53 的 harmonised 明细存在, 用其符号/数值覆盖独立重算的 wald 列
h1 <- file.path(res_dir, "harmonised_core_ldpruned.csv")
h2 <- file.path(res_dir, "harmonised_ukb_ldpruned.csv")
if (file.exists(h1) && file.exists(h2)) {
  hc <- rbind(fread(h1), fread(h2), fill = TRUE)
  hc <- hc[gene_symbol == "SELENOT"]
  hc[, rsid := SNP]
  # key37 join 的行 SNP 列是 variant_id (小写), 大小写不敏感地映射回 rsid
  vid2rs <- iv[, .(vkey = tolower(variant_id), rsid_lead = rsid)][!duplicated(vkey)]
  hc[, rsid_key := tolower(rsid)]
  hc <- merge(hc, vid2rs, by.x = "rsid_key", by.y = "vkey", all.x = TRUE)
  hc[!is.na(rsid_lead), rsid := rsid_lead]
  hc[, c("rsid_key", "rsid_lead") := NULL]
  # 以 harmonised 表为主表 (18 行, 含本地文件等位无法独立匹配的 90th 行)
  main <- rbind(fread(file.path(res_dir, "mr_core_ldpruned.csv")),
                fread(file.path(res_dir, "mr_ukb_pilling_ldpruned.csv")), fill = TRUE)
  main <- main[gene_symbol == "SELENOT" & method == "Wald ratio",
               .(outcome, region, main_b = b, main_se = se, main_p = pval)]
  s4 <- merge(hc[, .(rsid, outcome, region, b_exp = beta.exposure, b_out_h = beta.outcome,
                     out_ea = effect_allele.outcome, out_beta = beta.outcome,
                     out_se = se.outcome, out_p = pval.outcome,
                     out_eaf = eaf.outcome, har_eff_exp = effect_allele.exposure)],
              main, by = c("outcome", "region"), all.x = TRUE)
  s4 <- merge(s4, eqtl[, .(rsid, region, eqtl_alt = alt, eqtl_ref = ref,
                           eqtl_slope = slope, eqtl_slope_se = slope_se,
                           eqtl_pval = pval_nominal, eqtl_maf = maf, f_stat)],
              by = c("rsid", "region"), all.x = TRUE)
  s4[, wald_b := b_out_h / b_exp]
  s4[, wald_se := out_se / abs(eqtl_slope)]
  s4[, wald_p := main_p]
  s4[, r2_exposure := 2 * eqtl_slope^2 * eqtl_maf * (1 - eqtl_maf)]
  # r2_outcome: beta 需与其 EAF 同等位——harmonised 翻转行频率 = 1 - eaf.outcome
  s4[, eaf_used := fifelse(har_eff_exp == out_ea, out_eaf, 1 - out_eaf)]
  s4[, r2_outcome := fifelse(is.na(eaf_used), NA_real_,
                             2 * wald_b^2 * eaf_used * (1 - eaf_used))]
  s4[, steiger_correct := fifelse(is.na(r2_outcome), NA, r2_exposure > r2_outcome)]
  setorder(s4, outcome, region)
  cat("S4 harmonised 主表行数:", nrow(s4), " 主表 join 命中:", sum(!is.na(s4$main_p)), "\n")
}
fwrite(s4, file.path(res_dir, "si_table_s4_tool_details.csv"))
cat("S4 行数:", nrow(s4), " Wald p 范围:", signif(range(s4$wald_p, na.rm = TRUE), 2), "\n")

## ---------- 5. 锚点表 (N1): rs4420638 原始输出, 4 个结局文件 ----------
anchor_ids <- c(GCST006699 = "ebi-a-GCST006699", GCST006696 = "ebi-a-GCST006696",
                GCST006697 = "ebi-a-GCST006697", GCST006701 = "ebi-a-GCST006701")
anch <- rbindlist(lapply(names(anchor_ids), function(nm) {
  d <- tryCatch(as.data.table(extract_outcome_data("rs4420638", anchor_ids[[nm]], proxies = FALSE)),
                error = function(e) NULL)
  if (is.null(d) || !nrow(d)) return(NULL)
  data.table(outcome = nm, snp = "rs4420638", effect_allele = d$effect_allele.outcome[1],
             other_allele = d$other_allele.outcome[1], beta = d$beta.outcome[1],
             se = d$se.outcome[1], eaf = d$eaf.outcome[1])
}))
anch[, note := "G allele = shorter lifespan (APOE-e4 tag, literature anchor)"]
fwrite(anch, file.path(res_dir, "si_table_s5_anchor.csv"))
cat("锚点表:\n"); print(anch)

## ---------- 6. MDE 表 (N3): 2.8 x SE (80% power, two-sided alpha 0.05) ----------
core <- fread(file.path(res_dir, "mr_core_ldpruned.csv"))
ukbp <- fread(file.path(res_dir, "mr_ukb_pilling_ldpruned.csv"))
d <- rbind(core, ukbp, fill = TRUE)[gene_symbol == "SELENOT" & method == "Wald ratio"]
d[, mde_80 := 2.8 * se]
d <- d[, .(outcome, region, se, mde_80, pval)]
fwrite(d, file.path(res_dir, "si_table_s6_mde.csv"))
cat("MDE 行数:", nrow(d), " 最大 MDE:", signif(max(d$mde_80), 2), "\n")

## ---------- 7. pruned 口径 pheWAS (N2②③): 3 lead × 关键结局, 单 SNP 口径 ----------
PHE <- c(AD_2019 = "ebi-a-GCST90027158", cognition_Davies2018 = "ebi-a-GCST006572",
         cognition_small = "ieu-a-1061", BMI = "ebi-a-GCST90029007",
         T2D = "ieu-a-26", education_years2013 = "ieu-a-1239")
cat("pheWAS 提取 3 rsid x", length(PHE), "结局 ...\n")
ph <- list()
for (nm in names(PHE)) {
  dd <- tryCatch(as.data.table(extract_outcome_data(LEADS$rsid, PHE[[nm]], proxies = FALSE)),
                 error = function(e) { cat("  fail:", nm, conditionMessage(e), "\n"); NULL })
  if (is.null(dd) || !nrow(dd)) next
  for (i in seq_len(nrow(dd))) {
    r <- LEADS$rsid[LEADS$rsid == dd$SNP[i]]
    if (!length(r)) next
    e <- eqtl[rsid == r]
    ph[[length(ph) + 1]] <- data.table(rsid = r, region = e$region,
      outcome = nm, outcome_id = PHE[[nm]],
      ea = dd$effect_allele[i], beta_out = dd$beta.outcome[i], se_out = dd$se.outcome[i],
      p_out = dd$pval.outcome[i], eaf_out = dd$eaf.outcome[i], n_out = dd$n.outcome[i])
  }
}
ph <- rbindlist(ph, fill = TRUE)
# 单 SNP Wald (eQTL slope 对 alt; 翻转按 EA 匹配)
ph <- merge(ph, eqtl[, .(rsid, region, eqtl_alt = alt, eqtl_ref = ref, eqtl_slope = slope, f_stat)],
            by = c("rsid", "region"), all.x = TRUE)
ph[, flip := fifelse(ea == eqtl_ref, -1, 1)]
ph[, wald_b := flip * beta_out / eqtl_slope]
ph[, wald_se := se_out / abs(eqtl_slope)]
ph[, wald_p := 2 * pnorm(-abs(wald_b / wald_se))]
fwrite(ph, file.path(res_dir, "si_table_s7_phewas_pruned.csv"))
cat("pheWAS 行数:", nrow(ph), "\n"); print(ph[outcome %in% c("AD_2019", "cognition_Davies2018", "education_years2013"),
      .(rsid, outcome, wald_b = signif(wald_b, 3), wald_p = signif(wald_p, 3), p_out = signif(p_out, 3))])
cat("=== DONE ===\n")
