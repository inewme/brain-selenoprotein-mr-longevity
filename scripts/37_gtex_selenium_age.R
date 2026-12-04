# 37_gtex_selenium_age.R — 交付⑤: GTEx v8 独立脑队列 SELENOT/硒通路表达~年龄复制检验
# 数据: GTEx v8 分组织 TPM (13 脑区 + whole_blood), 样本属性 + 受试者年龄档 (20-29 ... 70-79)
# 本地已用 gtex_filter_local.py 从各组织 gct 抽取硒基因 20 行/组织 -> selenium_expression_gtex.tsv
# 输出: results/gtex_selenium_expression_age.csv
# 措辞: 观察性表达~年龄关联, nominal / FDR; 不作因果声明
suppressMessages({ library(data.table); library(limma) })
base <- "d:/code/bioinformatics/life/sl"
d <- file.path(base, "data", "raw", "gtex_age")
res_dir <- file.path(base, "results")

expr <- fread(file.path(d, "selenium_expression_gtex.tsv"))
attr <- fread(file.path(d, "sample_attributes.txt"))
pheno <- fread(file.path(d, "subject_phenotypes.txt"))
cat("expr rows:", nrow(expr), " tissues:", length(unique(expr$tissue)), "\n")

## 年龄档 → 中点 (岁)
pheno[, AGE_mid := fcase(
  AGE == "20-29", 25, AGE == "30-39", 35, AGE == "40-49", 45,
  AGE == "50-59", 55, AGE == "60-69", 65, AGE == "70-79", 75,
  default = NA_real_)]
pheno[, subj := SUBJID]
attr[, subj := sub("^(GTEX-[^-]+)-.*$", "\\1", SAMPID)]
amap <- merge(attr[, .(SAMPID, SMTSD, subj)], pheno[, .(subj, AGE_mid, SEX)], by = "subj", all.x = TRUE)

rename <- c(SELENOT="ENSG00000198843", SELENOP="ENSG00000250722", SELENOS="ENSG00000131871",
            SELENOF="ENSG00000183291", SELENOH="ENSG00000211450", SELENOI="ENSG00000138018",
            SELENOO="ENSG00000073169", SELENOK="ENSG00000113811", SELENOM="ENSG00000198832",
            SELENOW="ENSG00000178980", SELENON="ENSG00000162430", TXNRD1="ENSG00000198431",
            TXNRD2="ENSG00000184470", TXNRD3="ENSG00000197763", GPX1="ENSG00000233276",
            GPX3="ENSG00000211445", GPX4="ENSG00000167468", DIO1="ENSG00000211452",
            DIO2="ENSG00000211448", DIO3="ENSG00000197406")
sel_genes <- names(rename)

out <- list()
expr[, gene_symbol := ifelse(gene_symbol %in% c("SELT","SEPP1","VIMP","SEPS1","SEP15","SELK","SELM","SELO","SEPW1","SEPN1"),
                             names(rename)[match(gene_symbol, unname(rename))],
                             gene_symbol)]  # ENSG 已对齐, 旧符号也归一
for (t in unique(expr$tissue)) {
  e <- expr[tissue == t]
  wide <- dcast(e, gene_symbol ~ SAMPID, value.var = "tpm")
  m <- as.matrix(wide[, -1]); rownames(m) <- wide$gene_symbol
  keep_s <- colnames(m)[colnames(m) %in% amap$SAMPID]
  keep_s <- keep_s[!is.na(amap[match(keep_s, amap$SAMPID), AGE_mid])]
  m <- m[, keep_s, drop = FALSE]
  pd <- amap[match(keep_s, amap$SAMPID), .(AGE_mid, SEX)]
  pd[, sex := factor(ifelse(SEX == 1, "M", "F"))]
  cat("==", t, " n =", ncol(m), "\n")
  if (ncol(m) < 20 || length(unique(pd$AGE_mid)) < 3) next
  class(m) <- "numeric"
  X <- log2(m + 1)
  des <- model.matrix(~ AGE_mid + sex, data = pd)
  fit <- eBayes(lmFit(X, des))
  tt <- topTable(fit, coef = "AGE_mid", number = Inf, sort.by = "none")
  tt <- data.frame(gene_symbol = rownames(tt), beta_per_year = tt$logFC,
                   t_age = tt$t, p_age = tt$P.Value, stringsAsFactors = FALSE)
  tt$beta_per_decade <- tt$beta_per_year * 10
  tt$adj_p_within_tissue <- p.adjust(tt$p_age, method = "BH")
  tt$tissue <- t; tt$n <- ncol(m)
  out[[t]] <- tt[, c("gene_symbol","tissue","n","beta_per_decade","t_age","p_age","adj_p_within_tissue")]
}
res <- rbindlist(out, fill = TRUE)
fwrite(res, file.path(res_dir, "gtex_selenium_expression_age.csv"))

## SELENOT 各组织
sel4 <- res[gene_symbol == "SELENOT"]
cat("\n=== GTEx SELENOT ~ age (beta = log2 TPM change per decade) ===\n")
print(sel4[order(tissue)])

## 脑区 Stouffer meta (与项目风格一致)
brain <- res[tissue != "whole_blood" & gene_symbol == "SELENOT"]
brain[, w := sqrt(n)]
z <- sum(brain$t_age * brain$w) / sqrt(sum(brain$w^2))
cat("\n=== SELENOT 脑区 Stouffer meta ===\n")
cat("z_meta =", round(z, 3), " p =", signif(pnorm(z), 3),
    " n_region =", nrow(brain), " n_down =", sum(brain$t_age < 0), "/", nrow(brain), "\n")

## 全家族方向概览
fam <- res[, .(n_tissue = .N, n_down = sum(t_age < 0), min_p = min(p_age)), by = gene_symbol]
cat("\n=== 家族方向概览 (GTEx 14 组织) ===\n")
print(fam[order(min_p)])
cat("=== DONE ===\n")
