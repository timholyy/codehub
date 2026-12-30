rm(list=ls())
# 导入函数
libSources <- list.files("/Pub/Users/cuiye/RCodes/UserCode/", recursive = TRUE, full.names = TRUE, pattern = "\\.R$")
invisible(lapply(libSources,source))
source("src/0.config.R")
# 设置结果路径
od = "results/2.model/deg/"
suppressWarnings(dir.create(od,recursive=TRUE))

# 导入数据
load("results/2.model/xgene_cluster.RData")
load("data/train_data.RData")
# one vs rest做差异，取上调的并集
unique_cluster <- unique(xgene_cluster$Cluster) %>% sort()
combine_deg_res <- map_dfr(unique_cluster, function(cluster) {
    sample_pdata <- xgene_cluster %>% dplyr::mutate(Cluster = ifelse(Cluster == cluster, cluster, "Rest"))
    deg_res <- limma_deg(
        od = od, DEG_exp = train_data$tumor_exprs, DEG_pdata = sample_pdata,
        controlLabel = "Rest", caseLabel = cluster,
        DEG_FC = parameter_list$log2fc, DEG_P = parameter_list$deg_p, pvalue = NULL, saveplot = TRUE, color_fun = color_fun1
    )
    return(deg_res$nrDEG %>% rownames_to_column("gene") %>% dplyr::mutate(Cluster = cluster))
})
combine_deg_res %>% filter(Diff == "up") %>% dplyr::pull(Cluster) %>% table()
combine_deg_res %>% head
deg_gene <- combine_deg_res %>%
    dplyr::filter(Diff == "up") %>%
    pull(gene) %>%
    unique()
write.table(deg_gene, file = str_glue("{od}/SupplementaryTable_combine_DEGs.txt"), sep = "\t", quote = F, row.names = F, col.names = F)
save(deg_gene, file = str_glue("{od}/deg_gene.RData"))

# deg_res <- limma_deg(
#     od = od, DEG_exp = train_data$tumor_exprs, DEG_pdata = xgene_cluster,
#     controlLabel = "Cluster1", caseLabel = "Cluster2",
#     DEG_FC = parameter_list$log2fc, DEG_P = parameter_list$deg_p, pvalue = NULL, saveplot = TRUE, color_fun = color_fun1
# )
fun_res <- enrich(genetype = "DEGs", genelist = deg_gene, od = od)
