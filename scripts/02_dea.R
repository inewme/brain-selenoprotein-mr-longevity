# 02_dea.R — GSE11882 四脑区年龄相关 DEG（limma）
# 输入: data/raw/GSE11882_series_matrix.txt.gz, data/ref/GPL570.annot.gz
# 输出: results/DEG_GSE11882_<region>.csv + results/GSE11882_all_results.rds
suppressPackageStartupMessages({library(limma)})

raw_dir <- 'D:/code/bioinformatics/life/sl/data/raw'
ref_dir <- 'D:/code/bioinformatics/life/sl/data/ref'
res_dir <- 'D:/code/bioinformatics/life/sl/results'
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

## ---- 1. 解析 series matrix ----
gz <- gzfile(file.path(raw_dir, 'GSE11882_series_matrix.txt.gz'), 'rt')
lines <- readLines(gz)
close(gz)

meta_start <- grep('^!Sample_title', lines)[1]
title_l  <- strsplit(gsub('^!Sample_title\t', '', lines[meta_start]), '\t')[[1]]
char_ls  <- lines[grep('^!Sample_characteristics_ch1', lines)]
chars    <- lapply(char_ls, function(l) gsub('"', '', strsplit(gsub('^!Sample_characteristics_ch1\t', '', l), '\t')[[1]]))
n <- length(title_l)
stopifnot(all(lengths(chars) == n))

region <- sub('.*brain region: ', '', chars[[grep('brain region', char_ls)[1]]])
sex    <- sub('.*gender: ', '',      chars[[grep('gender', char_ls)[1]]])
age    <- as.numeric(sub('.*age \\(yrs\\): ', '', chars[[grep('age \\(yrs\\)', char_ls)[1]]]))
indiv  <- sub('.*individual: ', '',  chars[[grep('individual', char_ls)[1]]])
indiv  <- sub(', [CA]+$', '', indiv)

## ---- 2. 表达矩阵 ----
t0 <- grep('^!series_matrix_table_begin', lines)
t1 <- grep('^!series_matrix_table_end', lines)
tab <- read.delim(text = lines[(t0 + 1):(t1 - 1)], check.names = FALSE)
expr <- as.matrix(tab[, -1])
rownames(expr) <- tab[[1]]
colnames(expr) <- sub('.*\\.(CEL|cel)$', '', colnames(expr))  # GSM ID 作为列名
cat('表达矩阵:', nrow(expr), '探针 x', ncol(expr), '样本\n')

# 样本对齐: 表达列名与元数据顺序（series matrix 的 GSM 顺序 = 元数据顺序）
gsml <- strsplit(gsub('^!Sample_geo_accession\t', '', lines[grep('^!Sample_geo_accession', lines)[1]]), '\t')[[1]]
gsml <- gsub('"', '', gsml)
idx <- match(gsml, colnames(expr))
stopifnot(!any(is.na(idx)))
expr <- expr[, idx]

pd <- data.frame(gsm = gsml, region, sex, age, indiv)
cat('样本:', nrow(pd), '| 年龄:', range(pd$age)[1], '-', range(pd$age)[2], '\n')
print(table(pd$region))

## ---- 3. 探针注释 (GPL570.annot.gz: 键值块格式) ----
con <- gzfile(file.path(ref_dir, 'GPL570.annot.gz'), 'rt')
annot_lines <- readLines(con)
close(con)
# annot 文件: 定位以 ID\t 开头且含 Gene symbol 的表头行, 从该行读表
hdr_idx <- grep('^ID\t', annot_lines)
hdr_idx <- hdr_idx[grepl('Gene symbol', annot_lines[hdr_idx])][1]
stopifnot(!is.na(hdr_idx))
annot_tab <- read.delim(text = annot_lines[hdr_idx:length(annot_lines)], check.names = FALSE)
annot_tab <- annot_tab[!duplicated(annot_tab[[1]]), ]
sym_col <- grep('Gene symbol', names(annot_tab), value = TRUE)[1]
cat('注释探针:', nrow(annot_tab), '符号列:', sym_col, '\n')

common <- intersect(rownames(expr), annot_tab[[1]])
expr <- expr[common, ]
gene_sym <- annot_tab[[sym_col]][match(common, annot_tab[[1]])]
# 同基因多探针: limma 按 probe 报告, 保留 gene 映射列即可

## ---- 4. 分区 limma: expression ~ age + sex ----
all_res <- list()
for (rg in unique(pd$region)) {
  sel <- pd$region == rg
  if (sum(sel) < 15 || length(unique(pd$age[sel])) < 5) { cat(rg, '样本不足, 跳过\n'); next }
  E <- expr[, sel]
  if (max(abs(E)) > 100) E <- log2(pmax(E, 1))          # 防: 未取 log 的矩阵
  d <- data.frame(age = pd$age[sel], sex = factor(pd$sex[sel]))
  design <- model.matrix(~ age + sex, data = d)
  fit <- lmFit(E, design)
  fit <- eBayes(fit)
  tt <- topTable(fit, coef = 'age', number = Inf, sort.by = 'p')
  tt$ID <- rownames(tt)
  tt$gene_symbol <- gene_sym[match(tt$ID, common)]
  tt <- tt[, c('ID', 'gene_symbol', 'logFC', 'AveExpr', 't', 'P.Value', 'adj.P.Val')]
  tt$region <- rg
  write.csv(tt, file.path(res_dir, sprintf('DEG_GSE11882_%s.csv', gsub(' ', '_', rg))),
            row.names = FALSE)
  all_res[[rg]] <- tt
  cat(sprintf('%s: n=%d, 年龄相关 DEG (FDR<0.05): %d\n',
              rg, sum(sel), sum(tt$adj.P.Val < 0.05, na.rm = TRUE)))
}
saveRDS(all_res, file.path(res_dir, 'GSE11882_all_results.rds'))
cat('=== DONE ===\n')
