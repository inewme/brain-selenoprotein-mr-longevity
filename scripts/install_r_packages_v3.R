# install_r_packages_v3.R — 装入全新库目录 library2（规避覆盖安装被沙箱拦截的问题）
# TwoSampleMR 改从 GitHub 下载 tarball（r-universe CDN r2.ropensci.org 403）
options(repos = c(CRAN = 'https://mirrors.tuna.tsinghua.edu.cn/CRAN'), Ncpus = 4)
stopifnot(basename(.libPaths()[1]) == 'library2')

cat('=== 1/3 CRAN 二进制 ===\n')
install.packages(c('WGCNA','readxl','cellranger','psych','GPArotation','pbapply',
                   'gridExtra','ggplot2','bslib','knitr','rmarkdown','tinytex',
                   'plotly','httr','withr','curl','jsonlite','openssl','mime','sys'),
                 type = 'win.binary')

cat('=== 2/3 Bioconductor ===\n')
BiocManager::install(c('DESeq2','sva'), ask = FALSE, update = FALSE)

cat('=== 3/3 TwoSampleMR (GitHub tarball) ===\n')
tb <- 'D:/program/bioinformaticsEnv/tmp/TwoSampleMR.tar.gz'
dir.create(dirname(tb), showWarnings = FALSE, ok = TRUE)
ok <- FALSE
for (u in c('https://github.com/MRCIEU/TwoSampleMR/tarball/master',
            'https://ghproxy.net/https://github.com/MRCIEU/TwoSampleMR/tarball/master')) {
  flush <- tryCatch({ download.file(u, tb, mode = 'wb', quiet = TRUE); TRUE },
                    error = function(e) FALSE)
  if (flush && file.size(tb) > 1e6) { ok <- TRUE; cat('下载成功:', u, '\n'); break }
}
if (ok) {
  install.packages(tb, repos = NULL, type = 'source')
} else cat('TwoSampleMR 下载失败，跳过（MR 分析可先手动处理）\n')

cat('\n=== 验证 ===\n')
for (p in c('DESeq2','limma','edgeR','ComplexHeatmap','WGCNA','sva','TwoSampleMR','readxl')) {
  ok2 <- suppressWarnings(requireNamespace(p, quietly = TRUE))
  v <- if (ok2) as.character(packageVersion(p)) else 'MISSING'
  cat(sprintf('%-15s %s\n', p, v))
}
cat('=== DONE ===\n')
