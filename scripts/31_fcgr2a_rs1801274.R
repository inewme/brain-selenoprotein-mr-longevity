# 31_fcgr2a_rs1801274.R — 四期补充: FCGR2A rs1801274 (H131R) 功能注释 + 直接检验
# 1) Ensembl VEP (grch37) 注释: 位置/后果/氨基酸/SIFT
# 2) GCST008598 本地直接检验 (b37 chr:pos)
# 3) UKB-PPP FCGR2A: rs1801274 是否在显著 cis 变异集 / 是否 lead
# 输出: results/fcgr2a_rs1801274.csv
suppressMessages({ library(httr); library(jsonlite); library(data.table) })
base <- "d:/code/bioinformatics/life/sl"
res_dir <- file.path(base, "results")
ref_dir <- file.path(base, "data/ref")
setwd(base)

OUT_CSV <- file.path(res_dir, "fcgr2a_rs1801274.csv")
cat("=== 31_fcgr2a_rs1801274.R ===\n")

## 1. VEP 注释 (grch37)
cat("VEP 注释 rs1801274 (grch37) ...\n")
r <- GET("https://grch37.rest.ensembl.org/vep/human/id/rs1801274",
         query = list(content_type = "application/json"),
         add_headers(Content = "application/json"), timeout(30))
stopifnot(status_code(r) == 200)
vep <- fromJSON(content(r, "text"), simplifyDataFrame = TRUE)
vep1 <- vep[1, ]
chr37 <- as.character(vep1$seq_region_name[1])
start37 <- as.integer(vep1$start[1])
g0 <- function(x) if (is.null(x) || length(x) == 0) NA_character_ else as.character(x[1])
tc <- vep1$transcript_consequences[[1]]
tc_row <- if ("canonical" %in% names(tc) && any(!is.na(tc$canonical))) tc[which(!is.na(tc$canonical))[1], ] else tc[1, ]
cv <- if (is.null(vep1$colocated_variants)) NULL else vep1$colocated_variants[[1]]
info <- data.frame(
  rsid = "rs1801274", gene = g0(tc_row$gene_symbol),
  consequence = paste(unlist(tc_row$consequence_terms), collapse = ","),
  amino_acids = g0(tc_row$amino_acids),
  codon = g0(tc_row$codons),
  protein_position = paste(tc_row$protein_start[1], tc_row$protein_end[1], sep = "-"),
  sift = g0(tc_row$sift_prediction),
  polyphen = g0(tc_row$polyphen_prediction),
  clinvar = if (is.null(cv)) NA_character_
            else paste(unique(as.character(cv$clinvar_clinical_significance[!is.na(cv$clinvar_clinical_significance)])), collapse = ";"),
  chr = chr37, pos = start37, stringsAsFactors = FALSE)
cat("VEP: ", info$gene, " ", info$consequence, " AA=", info$amino_acids,
    " SIFT=", info$sift, " chr", info$chr, ":", info$pos, "\n", sep = "")

## 2. GCST008598 本地直接检验
cat("GCST008598 查找 ", info$chr, ":", info$pos, " ...\n", sep = "")
o8 <- fread(file.path(ref_dir, "GCST008598_Results_90th_percentile.txt.gz"), showProgress = FALSE)
o8[, key := paste0(Chr, ":", Position)]
hit8 <- o8[key == paste0(info$chr, ":", info$pos)]
if (nrow(hit8)) {
  info$outcome_gcst008598_beta <- hit8$Beta[1]
  info$outcome_gcst008598_se <- hit8$SE[1]
  info$outcome_gcst008598_p <- hit8$Pvalue[1]
  cat("GCST008598: Beta=", hit8$Beta[1], " SE=", hit8$SE[1], " p=", hit8$Pvalue[1], "\n")
} else {
  info$outcome_gcst008598_p <- NA_real_
  cat("GCST008598: 该位点无结果\n")
}
rm(o8); invisible(gc())

## 3. UKB-PPP FCGR2A
fc_sig <- file.path(res_dir, "coloc_tmp", "ukbppp", "FCGR2A_sig.tsv")
if (file.exists(fc_sig)) {
  d <- fread(fc_sig)
  inSig <- sum(grepl("rs1801274", d$rs, fixed = TRUE))
  info$ukbppp_in_sig_variants <- inSig
  cat("UKB-PPP FCGR2A 显著集含 rs1801274:", inSig, "行\n")
  if (inSig > 0) {
    m <- d[grepl("rs1801274", rs, fixed = TRUE)][1]
    info$ukbppp_beta <- m$beta; info$ukbppp_se <- m$se; info$ukbppp_p <- m$p
    cat("UKB-PPP: beta=", m$beta, " se=", m$se, " p=", m$p, "\n")
  }
}
ivc <- file.path(res_dir, "ukbppp_iv_clumped.csv")
if (file.exists(ivc)) {
  d <- fread(ivc)
  lead <- d[gene == "FCGR2A"][order(as.numeric(p))][1]
  if (nrow(lead)) {
    info$ukbppp_lead_rsid <- lead$rs; info$ukbppp_lead_p <- lead$p
    info$ukbppp_lead_is_rs1801274 <- grepl("rs1801274", lead$rs, fixed = TRUE)
    cat("UKB-PPP FCGR2A lead:", lead$rs, "p=", lead$p, " (is rs1801274:", grepl("rs1801274", lead$rs, fixed = TRUE), ")\n")
  }
}
fwrite(info, OUT_CSV)
cat("\n=== 汇总 ===\n")
print(t(info))
cat("=== DONE ===\n")
