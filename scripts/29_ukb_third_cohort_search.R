# 29_ukb_third_cohort_search.R — 检索 OpenGWAS 中可用的第三寿命队列
suppressMessages({ library(ieugwasr) })
gi <- gwasinfo()
cat("gwasinfo 总数据集:", nrow(gi), "\n")
kw <- "lifespan|longevity|parental|parents|survival|age at death|oldest|centenar"
hit <- gi[grepl(kw, gi$trait, ignore.case = TRUE) |
          grepl(kw, gi$background, ignore.case = TRUE) |
          grepl(kw, gi$title, ignore.case = TRUE), ]
cols <- intersect(c("id", "trait", "year", "author", "population", "group_name", "nsnp", "sample_size", "consortium"), names(hit))
hit <- hit[order(hit$sample_size, decreasing = TRUE), cols]
cat("候选队列:", nrow(hit), "\n")
print(as.data.frame(hit), right = FALSE)
