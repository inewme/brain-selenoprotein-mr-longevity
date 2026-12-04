# 06_wgcna.R — GSE11882 全脑 WGCNA：年龄相关模块 + 枢纽基因
# 策略: 173 样本合并，表达矩阵对 region+sex 回归取残差，再建网络；
#       模块特征基因(ME)与年龄的相关即为控制混杂后的年龄关联
# 输入: data/raw/GSE11882_series_matrix.txt.gz, data/ref/GPL570.annot.gz
# 输出: results/wgcna_modules.csv, results/wgcna_eigengene_age.csv,
#       results/wgcna_hubs.csv, results/wgcna_dendro.png
suppressPackageStartupMessages({library(WGCNA); library(limma); library(data.table)})
options(stringsAsFactors = FALSE)
allowWGCNAThreads()

raw_dir <- 'D:/code/bioinformatics/life/sl/data/raw'
ref_dir <- 'D:/code/bioinformatics/life/sl/data/ref'
res_dir <- 'D:/code/bioinformatics/life/sl/results'
setwd('D:/code/bioinformatics/life/sl')

## ---- 1. 数据加载（与 02_dea.R 相同逻辑）----
gz <- gzfile(file.path(raw_dir, 'GSE11882_series_matrix.txt.gz'), 'rt')
lines <- readLines(gz); close(gz)

meta_start <- grep('^!Sample_title', lines)[1]
title_l <- strsplit(gsub('^!Sample_title\t', '', lines[meta_start]), '\t')[[1]]
char_ls <- lines[grep('^!Sample_characteristics_ch1', lines)]
chars <- lapply(char_ls, function(l) gsub('"', '', strsplit(gsub('^!Sample_characteristics_ch1\t', '', l), '\t')[[1]]))
region <- sub('.*brain region: ', '', chars[[grep('brain region', char_ls)[1]]])
sex <- sub('.*gender: ', '', chars[[grep('gender', char_ls)[1]]])
age <- as.numeric(sub('.*age \\(yrs\\): ', '', chars[[grep('age \\(yrs\\)', char_ls)[1]]]))

t0 <- grep('^!series_matrix_table_begin', lines)
t1 <- grep('^!series_matrix_table_end', lines)
tab <- read.delim(text = lines[(t0 + 1):(t1 - 1)], check.names = FALSE)
expr <- as.matrix(tab[, -1])
rownames(expr) <- tab[[1]]
colnames(expr) <- sub('.*\\.(CEL|cel)$', '', colnames(expr))

gsml <- strsplit(gsub('^!Sample_geo_accession\t', '', lines[grep('^!Sample_geo_accession', lines)[1]]), '\t')[[1]]
gsml <- gsub('"', '', gsml)
expr <- expr[, match(gsml, colnames(expr))]

## ---- 2. 探针 -> 基因 (collapseRows: 每基因取平均表达最高的探针) ----
con <- gzfile(file.path(ref_dir, 'GPL570.annot.gz'), 'rt')
annot_lines <- readLines(con); close(con)
hdr_idx <- grep('^ID\t', annot_lines)
hdr_idx <- hdr_idx[grepl('Gene symbol', annot_lines[hdr_idx])][1]
annot_tab <- read.delim(text = annot_lines[hdr_idx:length(annot_lines)], check.names = FALSE)
annot_tab <- annot_tab[!duplicated(annot_tab[[1]]), ]
sym_col <- grep('Gene symbol', names(annot_tab), value = TRUE)[1]

common <- intersect(rownames(expr), annot_tab[[1]])
expr <- expr[common, ]
gene_sym <- annot_tab[[sym_col]][match(common, annot_tab[[1]])]
keep <- !is.na(gene_sym) & gene_sym != '' & !grepl('///', gene_sym)
expr <- expr[keep, ]; gene_sym <- gene_sym[keep]
cat('带符号探针:', nrow(expr), '\n')

if (max(abs(expr)) > 100) expr <- log2(pmax(expr, 1))
best <- collapseRows(expr, rowGroup = gene_sym, rowID = rownames(expr))$datETcollapsed
cat('合并后基因:', nrow(best), 'x', ncol(best), '样本\n')

## ---- 3. 残差化 (region + sex) 与高变异基因筛选 ----
pd <- data.frame(region = factor(region), sex = factor(sex), age = age)
E <- best[, gsml]
design0 <- model.matrix(~ region + sex, data = pd)
residE <- t(apply(E, 1, function(y) lm(y ~ design0)$residuals))
colnames(residE) <- colnames(E)
mad_v <- apply(residE, 1, mad)
datExpr <- residE[rank(-mad_v) <= 8000, ]   # top 8000 by MAD
cat('WGCNA 输入:', nrow(datExpr), '基因\n')

## ---- 4. 软阈值 ----
powers <- c(1:10, 12, 14, 16)
sft <- pickSoftThreshold(t(datExpr), powerVector = powers, verbose = 0)
print(sft$powerEstimate)
power <- if (!is.na(sft$powerEstimate)) sft$powerEstimate else 6
cat('使用 power =', power, '\n')

## ---- 5. 建网 + 模块 ----
net <- blockwiseModules(t(datExpr), power = power, TOMType = 'unsigned',
                        networkType = 'signed', minModuleSize = 30,
                        reassignThreshold = 0, mergeCutHeight = 0.25,
                        numericLabels = TRUE, pamRespectsDendro = FALSE,
                        saveTOMs = FALSE, verbose = 0)
moduleColors <- labels2colors(net$colors)
cat('模块数:', length(unique(moduleColors)), '\n')
png(file.path(res_dir, 'wgcna_dendro.png'), width = 1800, height = 900)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                    'Module colors', dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()

## ---- 6. ME 与年龄关联 ----
MEs <- orderMEs(moduleEigengenes(t(datExpr), colors = moduleColors)$eigengenes)
me_age <- do.call(rbind, lapply(colnames(MEs), function(m) {
  ct <- cor.test(MEs[, m], pd$age, method = 'pearson')
  data.frame(module = m, cor_age = unname(ct$estimate), p = ct$p.value,
             n_genes = sum(moduleColors == sub('^ME', '', m)))
}))
me_age$fdr <- p.adjust(me_age$p, 'BH')
me_age <- me_age[order(me_age$p), ]
write.csv(me_age, file.path(res_dir, 'wgcna_eigengene_age.csv'), row.names = FALSE)
print(head(me_age, 10))

## ---- 7. 枢纽基因 (age 显著模块内 top kME) ----
# 中间产物落盘，后续修补不必重跑建网
saveRDS(list(datExpr = datExpr, MEs = MEs, moduleColors = moduleColors,
             me_age = me_age), file.path(res_dir, 'wgcna_net.rds'))

sig_mods <- setdiff(sub('^ME', '', me_age$module[me_age$fdr < 0.05]), 'grey')
gene_mod <- data.table(gene = rownames(datExpr), module = moduleColors)
# signedKME 输出行序与输入一致，直接按位置对齐，避免 rownames match 陷阱
kME <- signedKME(t(datExpr), MEs, corFnc = 'cor')
kME$gene <- rownames(datExpr)
cat('kME 列:', paste(grep('^kME', names(kME), value = TRUE), collapse = ', '), '\n')

hubs <- do.call(rbind, lapply(sig_mods, function(m) {
  col <- paste0('kME', m)
  if (!col %in% names(kME)) {
    # 兜底：直接算模块内基因与该 ME 的相关
    gm <- gene_mod[module == m]
    gm$kME <- as.numeric(cor(t(datExpr[gm$gene, , drop = FALSE]), MEs[, paste0('ME', m)]))
  } else {
    gm <- gene_mod[module == m]
    gm$kME <- kME[[col]][match(gm$gene, kME$gene)]
  }
  gm <- gm[order(-abs(gm$kME)), ]
  head(gm, 10)
}))
write.csv(gene_mod, file.path(res_dir, 'wgcna_modules.csv'), row.names = FALSE)
if (!is.null(hubs) && nrow(hubs) > 0) {
  hubs <- as.data.frame(hubs)[, c('module', 'gene', 'kME')]
  write.csv(hubs, file.path(res_dir, 'wgcna_hubs.csv'), row.names = FALSE)
  cat('\n年龄显著模块:', paste(sig_mods, collapse = ', '), '\n')
  print(head(hubs, 30))
}
cat('=== DONE ===\n')
