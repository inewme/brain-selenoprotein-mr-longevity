# 36_biomarker_expression_age.R — 交付④标志物层: SELENOT/硒通路基因表达-年龄相关 (candidate biomarker)
# 队列: ①脑 GSE11882 (meta 结果复用) ②全血 GSE103232 (DEG 复用)
#       ③外部 GSE262619 (健康 WBC, n=35, 22-88 y, RNA-seq counts) ④外部 GSE203024 (外周血 GPL570, 无癌子集 n~1800)
# 输出: results/biomarker_selenium_expression_age.csv
# 队列: ①脑 GSE11882 ②全血 GSE103232 ③GSE262619 ④GSE203024 ⑤GTEx whole blood (sample-level)
# 措辞: 表达-年龄相关 = candidate biomarker 证据, nominal; 不作"确证"
suppressMessages({
  library(data.table); library(limma); library(edgeR); library(rtracklayer)
})
base <- "d:/code/bioinformatics/life/sl"
raw_dir <- file.path(base, "data", "raw")
ref_dir <- file.path(base, "data", "ref")
res_dir <- file.path(base, "results")

cat("=== 36_biomarker_expression_age.R ===\n")

sel_genes <- c("SELENOT","SELT","SELENOP","SEPP1","SELENOS","VIMP","SEPS1","SELENOF","SEP15",
               "SELENOH","SELENOI","SELENOO","SELO","SELENOK","SELK","SELENOM","SELM",
               "SELENOW","SEPW1","SELENON","SEPN1","TXNRD1","TXNRD2","TXNRD3",
               "GPX1","GPX3","GPX4","DIO1","DIO2","DIO3")
# GPL570 旧 HGNC 符号 → 现行符号
alias <- c(SELT="SELENOT", SEPP1="SELENOP", VIMP="SELENOS", SEPS1="SELENOS", SEP15="SELENOF",
           SELO="SELENOO", SELK="SELENOK", SELM="SELENOM", SEPW1="SELENOW", SEPN1="SELENON")

## ---- ① 脑 GSE11882 ----
brain <- fread(file.path(res_dir, "DEG_GSE11882_meta_crossregion.csv"))
b <- brain[gene_symbol %in% sel_genes]
co1 <- data.table(gene_symbol = b$gene_symbol, cohort = "GSE11882_brain",
                  n = 63L, beta = NA_real_, t_or_z = b$z, p = b$p_meta, fdr = b$fdr_meta)
cat("脑 meta 命中硒基因:", nrow(co1), "\n")

## ---- ② 全血 GSE103232 ----
bl <- fread(file.path(res_dir, "DEG_GSE103232_blood.csv"))
bl <- bl[gene_symbol %in% sel_genes]
co2 <- data.table(gene_symbol = bl$gene_symbol, cohort = "GSE103232_blood",
                  n = 62L, beta = bl$logFC, t_or_z = bl$t, p = bl$P.Value, fdr = bl$adj.P.Val)
cat("全血 DEG 命中硒基因:", nrow(co2), "\n")

## ---- ③ GSE262619: RNA-seq counts (StringTie), limma-voom ~ 年龄组 ----
# count 列名 count.G{30/60/75}y_{FM} 为年龄组标签(11/10/14 例), 与 series matrix 连续年龄的
# 组人数完全吻合; 组内个体与具体年龄无法配对 → 按年龄组均值(30/60/75)建模
cnt_f <- file.path(raw_dir, "GSE262619_Raw_count.txt.gz")
sm_f  <- file.path(raw_dir, "GSE262619_series_matrix.txt.gz")
co3 <- NULL
if (file.exists(cnt_f)) {
  ct <- fread(cnt_f)
  ct[, id := gene_name]  # StringTie 组装矩阵: 已知基因也在 MSTRG id 下, 直接用 gene_name
  ct <- ct[, lapply(.SD, sum), by = id, .SDcols = patterns("^count")]
  cols <- names(ct)[-1]
  agegrp <- as.numeric(sub("^count\\.G(\\d+)y_.*$", "\\1", cols))
  stopifnot(!any(is.na(agegrp)))
  m <- as.matrix(ct[, -1]); rownames(m) <- ct$id
  pd <- data.frame(agegrp = agegrp)
  dge <- DGEList(counts = m)
  keep <- filterByExpr(dge, design = model.matrix(~ agegrp, pd))
  dge <- dge[keep, ]
  v <- voom(dge, model.matrix(~ agegrp, pd), plot = FALSE)
  fit <- eBayes(lmFit(v))
  tt <- topTable(fit, coef = "agegrp", number = Inf, sort.by = "none")
  tt <- data.frame(id = rownames(tt), tt)
  hit <- tt[!is.na(tt$id) & tt$id %in% sel_genes, ]
  co3 <- data.table(gene_symbol = hit$id, cohort = "GSE262619_WBC_RNAseq",
                    n = length(cols), beta = hit$logFC, t_or_z = hit$t,
                    p = hit$P.Value, fdr = hit$adj.P.Val)
  cat("GSE262619 命中硒基因:", nrow(co3), "\n")
} else cat("GSE262619 文件缺失, 跳过\n")

## ---- ④ GSE203024: GPL570, 无癌子集 ----
big_f <- file.path(raw_dir, "GSE203024_series_matrix.txt.gz")
co4 <- NULL
if (file.exists(big_f) && file.size(big_f) > 1e6) {
  # GPL570 注释
  ann <- readLines(gzfile(file.path(ref_dir, "GPL570.annot.gz")))
  hdr_idx <- grep("^ID\t", ann); hdr_idx <- hdr_idx[grepl("Gene symbol", ann[hdr_idx])][1]
  atab <- read.delim(text = ann[hdr_idx:length(ann)], check.names = FALSE)
  sym_col <- grep("Gene symbol", names(atab), value = TRUE)[1]
  atab <- atab[!duplicated(atab[[1]]), ]
  p2s <- setNames(atab[[sym_col]], as.character(atab[[1]]))
  sel_probes <- names(p2s)[p2s %in% sel_genes]
  close(gzfile(file.path(ref_dir, "GPL570.annot.gz")))
  cat("GPL570 硒基因探针:", length(sel_probes), "\n")
  # 单次流式: 收集表头(至 table_begin), 之后只保留硒基因探针行
  con <- gzfile(big_f); open(con)
  hdr <- character(0); hdr_line <- NULL; kept <- character(0); started <- FALSE
  repeat {
    l <- readLines(con, n = 2000)
    if (!length(l)) break
    if (!started) {
      tb <- grep("^!series_matrix_table_begin", l)
      if (length(tb)) {
        hdr <- c(hdr, l[seq_len(tb - 1)])
        hdr_line <- l[tb + 1]
        rest <- l[-(1:(tb + 1))]
        ids_row <- sub("\t.*$", "", rest)
        kept <- c(kept, rest[ids_row %in% sel_probes])
        started <- TRUE
      } else hdr <- c(hdr, l)
      next
    }
    if (any(grepl("^!series_matrix_table_end", l))) break
    ids_row <- gsub('"', "", sub("\t.*$", "", l))  # 矩阵第一列探针 ID 带引号
    kept <- c(kept, l[ids_row %in% sel_probes])
  }
  close(con)
  # 元数据行
  char_ls <- hdr[grep("^!Sample_characteristics_ch1", hdr)]
  get_vals <- function(kw) {
    l <- char_ls[grepl(kw, char_ls)][1]
    gsub('"', "", strsplit(l, "\t")[[1]][-1])
  }
  dx <- sub("cancer dx: ", "", get_vals("cancer dx"))
  age <- suppressWarnings(as.numeric(sub("age: ", "", get_vals("age:"))))
  sex <- sub("gender: ", "", get_vals("gender:"))
  gsml <- gsub('"', "", strsplit(gsub("^!Sample_geo_accession\t", "", hdr[grep("^!Sample_geo_accession", hdr)[1]]), "\t")[[1]])
  tab <- read.delim(text = c(hdr_line, kept), check.names = FALSE)
  tab[[1]] <- gsub('"', "", tab[[1]])  # 去掉探针 ID 引号
  expr <- as.matrix(tab[, -1]); rownames(expr) <- tab[[1]]
  idx <- match(colnames(tab)[-1], gsml)
  stopifnot(!any(is.na(idx)))
  sel <- dx[idx] == "no known cancer" & !is.na(age) & sex[idx] %in% c("M", "F")
  expr <- expr[, sel, drop = FALSE]; pd <- data.frame(age = age[idx][sel], sex = factor(sex[idx][sel]))
  cat("GSE203024 无癌子集:", ncol(expr), "样本\n")
  if (max(expr) > 100) expr <- log2(expr + 1)
  des <- model.matrix(~ age + sex, pd)
  fit <- eBayes(lmFit(expr, des))
  tt <- topTable(fit, coef = "age", number = Inf, sort.by = "none")
  tt <- data.frame(probe = rownames(tt), tt)
  tt$gene_symbol <- unname(p2s[tt$probe])
  tt <- tt[!is.na(tt$gene_symbol), ]
  ttd <- as.data.table(tt)[order(P.Value)]
  ttd <- ttd[!duplicated(gene_symbol)]
  hit <- ttd[gene_symbol %in% sel_genes]
  co4 <- data.table(gene_symbol = hit$gene_symbol, cohort = "GSE203024_blood_GPL570",
                    n = ncol(expr), beta = hit$logFC, t_or_z = hit$t,
                    p = hit$P.Value, fdr = hit$adj.P.Val)
  cat("GSE203024 命中硒基因:", nrow(co4), "\n")
} else cat("GSE203024 文件缺失/未完成下载, 跳过\n")

## ---- ⑤ GTEx whole blood (R5.4 第二轮审稿: 补齐 S1a 第四个外周队列, 数据复用 58 脚本输出) ----
# gtex_selenium_expression_age.csv: sample-level 表达-年龄 (tissue 级 limma), whole_blood n = 755
gt_wb <- fread(file.path(res_dir, "gtex_selenium_expression_age.csv"))
gt_wb <- gt_wb[tissue == "whole_blood" & gene_symbol %in% sel_genes]
co5 <- data.table(gene_symbol = gt_wb$gene_symbol, cohort = "GTEx_whole_blood",
                  n = gt_wb$n, beta = gt_wb$beta_per_decade, t_or_z = gt_wb$t_age,
                  p = gt_wb$p_age, fdr = gt_wb$adj_p_within_tissue)
cat("GTEx whole blood 命中硒基因:", nrow(co5), "\n")

## ---- 汇总 ----
all <- rbind(co1, co2, co3, co4, co5, fill = TRUE)
all[, gene_symbol := ifelse(gene_symbol %in% names(alias), unname(alias[gene_symbol]), gene_symbol)]
all[, direction := fifelse(is.na(beta), sign(t_or_z), sign(beta))]
fwrite(all, file.path(res_dir, "biomarker_selenium_expression_age.csv"))
sel4 <- all[gene_symbol == "SELENOT"]
cat("\n=== SELENOT 表达-年龄跨队列 ===\n")
print(sel4)
cons <- all[!is.na(beta), .(n_up = sum(direction == 1), n_total = .N), by = gene_symbol]
cat("\n=== 表达随年龄上调一致率 (beta>0, 限有 beta 的队列) ===\n")
print(cons[order(-n_total)])
cat("=== DONE ===\n")
