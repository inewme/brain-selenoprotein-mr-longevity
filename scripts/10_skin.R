# 10_skin.R — GSE226189 皮肤成纤维细胞（NIA GESTALT, 82 人 22-89 岁）随龄 DEG
# 输入: data/raw/GSE226189_RAW.tar（82 个 geneCOUNT.txt.gz, Ensembl ID + count）
#       data/ref/gencode.v44.annotation.gtf.gz（ENSG -> symbol）
# 模型: voom-limma, age 连续变量 + sex 校正
# 输出: results/DEG_GSE226189_skin.csv
suppressPackageStartupMessages({library(edgeR); library(limma); library(data.table)})
base <- 'D:/code/bioinformatics/life/sl'
raw_dir <- file.path(base, 'data/raw/GSE226189')
res_dir <- file.path(base, 'results')
setwd(base)
cat('=== 10_skin.R ===\n')

## 1. 解包（幂等）
untar(file.path(base, 'data/raw/GSE226189_RAW.tar'), exdir = raw_dir)
files <- list.files(raw_dir, 'geneCOUNT\\.txt\\.gz$', full.names = TRUE)
cat('geneCOUNT 文件:', length(files), '\n')

## 2. 组装 count 矩阵
lst <- lapply(files, function(f) {
  d <- read.delim(f, header = TRUE, check.names = FALSE)
  setNames(d[[2]], d[[1]])
})
names(lst) <- sub('_geneCOUNT\\.txt\\.gz$', '', basename(files))
counts <- do.call(cbind, lst)
cat('矩阵:', nrow(counts), '基因 x', ncol(counts), '样本\n')

## 3. 元数据（从文件名解析: GSM..._SKIN_AGE22_M_GR1_...）
parts <- strsplit(colnames(counts), '_')
pd <- data.frame(
  sample = colnames(counts),
  age = as.numeric(sub('^AGE', '', sapply(parts, `[`, 3))),
  sex = factor(sapply(parts, `[`, 4))
)
cat('年龄范围:', range(pd$age), '，性别:', table(pd$sex), '\n')

## 4. 过滤 + 归一化
keep <- rowSums(cpm(counts) > 1) >= 10
counts <- counts[keep, ]
cat('过滤后基因:', nrow(counts), '\n')
y <- DGEList(counts = counts)
y <- calcNormFactors(y, method = 'TMM')

## 5. ENSG -> symbol（GENCODE v44）
gtf <- file.path(base, 'data/ref/gencode.v44.annotation.gtf.gz')
gt <- fread(gtf, header = FALSE, skip = 3, sep = '\t',
            select = c(3, 9), col.names = c('type', 'attr'), showProgress = FALSE)
gt <- gt[type == 'gene']
s2e <- data.table(
  ensg = sub('\\.[0-9]+$', '', sub('^.*gene_id "([^"]+)".*$', '\\1', gt$attr)),
  gene_symbol = sub('^.*gene_name "([^"]+)".*$', '\\1', gt$attr)
)
s2e <- unique(s2e)
rm(gt); invisible(gc())
sym <- s2e$gene_symbol[match(rownames(counts), s2e$ensg)]
keep2 <- !is.na(sym) & !grepl('///', sym)
y <- y[keep2, ]
sym <- sym[keep2]
cat('带符号基因:', nrow(y), '\n')

## 6. voom-limma: age ~ sex
design <- model.matrix(~ sex + age, data = pd)
v <- voom(y, design)
fit <- lmFit(v, design)
fit <- eBayes(fit)
tab <- topTable(fit, coef = 'age', number = Inf, sort.by = 'none')
out <- data.frame(gene_symbol = sym, logFC = tab$logFC, AveExpr = tab$AveExpr,
                  t = tab$t, P.Value = tab$P.Value, adj.P.Val = tab$adj.P.Val, B = tab$B)
out <- out[order(out$P.Value), ]
fwrite(out, file.path(res_dir, 'DEG_GSE226189_skin.csv'))
cat('\n显著 DEG (FDR<0.05):', sum(out$adj.P.Val < 0.05),
    '（上调', sum(out$adj.P.Val < 0.05 & out$logFC > 0), '/ 下调',
    sum(out$adj.P.Val < 0.05 & out$logFC < 0), '）\n')
cat('\ntop10:\n')
print(head(out, 10))
cat('=== DONE ===\n')
