# 04_blood.R — GSE103232 全血年龄 DEG（voom）+ 脑-血一致性
suppressPackageStartupMessages({library(limma); library(edgeR); library(readxl); library(data.table)})

raw_dir <- 'D:/code/bioinformatics/life/sl/data/raw'
res_dir <- 'D:/code/bioinformatics/life/sl/results'

## ---- 1. 表达数据 ----
f <- file.path(raw_dir, 'GSE103232_hs_blood_batch2_counts_rpkm.xls')
cnt <- as.data.frame(read_excel(f, sheet = 'counts'))
gene_cols <- c('ID', 'external_gene_id', 'description', 'gene_biotype')
mat <- as.matrix(cnt[, !(names(cnt) %in% gene_cols)])
storage.mode(mat) <- 'numeric'
mat[is.na(mat)] <- 0
mx <- readLines(gzfile(file.path(raw_dir, 'GSE103232_series_matrix.txt.gz')))
gsm_col <- strsplit(gsub('^!Sample_title\t', '', mx[grep('^!Sample_title', mx)[1]]), '\t')[[1]]
gsm_col <- gsub('"', '', gsm_col)
# 样本列顺序 AA1..DD8 与 matrix 顺序一致（同批次命名）
stopifnot(identical(sort(colnames(mat)), sort(gsub('.*_blood_', '', gsub('"', '', gsm_col)))))

## ---- 2. 元数据: 年龄组 -> 数值年龄(组中值) ----
age_map <- c(AA = 26.5, BB = 47.5, CC = 62.5, DD = 77.5)
grp <- sub('\\d+$', '', colnames(mat))
pd <- data.frame(sample = colnames(mat), age = age_map[grp])
cat('样本:', nrow(pd), '| 年龄组:', paste(unique(grp), collapse = ','), '\n')

## ---- 3. 过滤 + voom ----
sel <- cnt$gene_biotype == 'protein_coding' & !duplicated(cnt$external_gene_id)
sel[is.na(sel)] <- FALSE
mat <- mat[sel, ]
gn <- cnt$external_gene_id[sel]
cat('过滤后基因:', nrow(mat), '\n')

dge <- DGEList(counts = mat, genes = gn)
keep <- filterByExpr(dge, design = model.matrix(~ age, pd))
dge <- dge[keep, ]
cat('表达可测基因:', nrow(dge), '\n')
v <- voom(dge, model.matrix(~ age, pd), plot = FALSE)
fit <- eBayes(lmFit(v))
tt <- topTable(fit, coef = 'age', number = Inf, sort.by = 'p')
tt$gene_symbol <- dge$genes$genes[match(rownames(tt), rownames(dge))]
tt <- tt[!is.na(tt$gene_symbol), ]
tt <- as.data.table(tt)
fwrite(as.data.frame(tt), file.path(res_dir, 'DEG_GSE103232_blood.csv'))
cat('全血年龄 DEG (FDR<0.05):', sum(tt$adj.P.Val < 0.05), '\n')

## ---- 4. 脑-血一致性 ----
brain <- fread(file.path(res_dir, 'DEG_GSE11882_meta_crossregion.csv'))
m <- merge(brain[, .(gene_symbol, z_brain = z, fdr_brain = fdr_meta)],
           tt[, .(gene_symbol, t_blood = t, fdr_blood = adj.P.Val)],
           by = 'gene_symbol')
cat('\n脑血共同检测基因:', nrow(m), '\n')
rho <- suppressWarnings(cor(m$z_brain, m$t_blood, method = 'spearman',
                            use = 'complete.obs'))
cat(sprintf('方向一致性 (Spearman of z): %.3f\n', rho))
cor.test(m$z_brain, m$t_blood, method = 'spearman',
         alternative = 'greater', exact = FALSE)$p.value |> (\(x) sprintf('单侧 p = %.2e\n', x))()

# 显著集重叠 (hypergeometric)
a <- m[fdr_brain < 0.05]$gene_symbol
b <- m[fdr_blood < 0.05]$gene_symbol
ov <- length(intersect(a, b))
N <- nrow(m)
cat(sprintf('脑显著 %d | 血显著 %d | 重叠 %d | 期望 %.0f | 倍数 %.1fx\n',
            length(a), length(b), ov, length(a) * length(b) / N,
            ov / (length(a) * length(b) / N)))
p_ov <- phyper(ov - 1, length(a), N - length(a), length(b), lower.tail = FALSE)
cat(sprintf('重叠富集 p (hypergeometric) = %.2e\n', p_ov))

fwrite(m, file.path(res_dir, 'brain_blood_concordance.csv'))
cat('\n--- 血液中与脑方向一致的 Top 15 年龄基因 ---\n')
top <- m[fdr_blood < 0.05][order(-abs(z_brain))][1:15]
print(top[, .(gene_symbol, z_brain, t_blood, fbr = fdr_brain, fbl = fdr_blood)])
cat('=== DONE ===\n')
