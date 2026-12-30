rm(list=ls())
# 导入函数
source("src/0.config.R")
conflict_prefer("between", "dplyr",quiet = TRUE)

# 设置结果路径
od <- "results/3.cluster/"
suppressWarnings(dir.create(od,recursive=TRUE))

# 导入数据
load("results/0.prepare/immunescore.RData")
load("results/2.model/xgene_cluster.RData")
load("results/0.prepare/hallmarkscore.RData")
# Adaptive
type28 <- readxl::read_xlsx(
    str_glue(("{Data_Center}/Gene_Sets/immune_features/28celltype_gene_PMID28052254.xlsx"))
    ,skip=2)
data <- type28 %>% 
    dplyr::filter(Immunity == "Adaptive") %>%
    pull(`Cell type`) %>%
    unique()
dir.create(str_glue("{od}immune_infiltration"))
characteristics_plot_by_group(
    characteristics_score = immunescore$ssgsea %>% select(sample, data),
    Group = xgene_cluster %>% column_to_rownames("sample"),
    od = str_glue("{od}immune_infiltration/ssgsea_adaptive"),
    type = "ssgsea",
    heatplot_by_scale = TRUE,
    cluster_rows = TRUE
)

# Innate
data <- type28 %>% 
    filter(Immunity == "Innate") %>%
    pull(`Cell type`) %>%
    unique()
characteristics_plot_by_group(
    characteristics_score = immunescore$ssgsea %>% select(sample, data),
    Group = xgene_cluster %>% column_to_rownames("sample"),
    od = str_glue("{od}immune_infiltration/ssgsea_innate/"),
    type = "ssgsea",
    heatplot_by_scale = TRUE, cluster_rows = TRUE
)

# other
lapply(c("cibersort", "xcell", "estimate"), function(x) {
    characteristics_plot_by_group(
        characteristics_score = immunescore[[x]],
        Group = xgene_cluster %>% column_to_rownames("sample"),
        od = str_glue("{od}immune_infiltration/other/"), type = x,
        heatplot_by_scale = TRUE,
        cluster_rows = TRUE
    )
})

# hallmark
characteristics_plot_by_group(
    characteristics_score = hallmarkscore$ssgsea,
    Group = xgene_cluster %>% column_to_rownames("sample"),
    od = str_glue("{od}hallmark"),
    type = "ssgsea",
    heatplot_by_scale = TRUE,
    cluster_rows = TRUE
)
