#' @TODO 计算每个cell_type分组的每种regulon modules活性
#' @title ### 根据CSI矩阵划分regulon modules并进行可视化
#' @param csi_df 数据框，regulons_csi结果，第一列为regulon_1，第二列为regulon_2，第三列为CSI
#' @param nclust 数值，模块划分数目
#' @param font_size_regulons 数值，regulon标签大小
#' @param od 字符，输出路径
#' @param color 字符向量，热图绘制主体颜色
#' @return
#' @examples
#' @author *CY*
#'
calc_csi_module_activity <- function(clusters_df = NULL, regulonAUC = NULL, metadata = NULL, cell_type_column = NULL, color = viridis::viridis(n = 10), od = getwd()) {
    metadata$cell_type <- metadata[, cell_type_column]
    regulonAUC_df <- AUCell::getAUC(regulonAUC) %>%
        t() %>%
        as.data.frame() %>%
        rownames_to_column("barcodes") %>%
        tidyr::pivot_longer(data = ., cols = -barcodes, values_to = "AUC", names_to = "regulon")
    merged_info <- metadata %>%
        rownames_to_column("barcodes") %>%
        merge(x = ., y = regulonAUC_df) %>%
        merge(x = ., y = clusters_df)
    csi_cluster_activity_wide <- merged_info %>%
        group_by(cell_type, csi_cluster) %>%
        summarize(mean_activity = mean(AUC)) %>%
        pivot_wider(names_from = "cell_type", values_from = "mean_activity") %>%
        column_to_rownames("csi_cluster")
    # 绘制热图
    suppressPackageStartupMessages(library(ComplexHeatmap))
    p <- Heatmap(as.matrix(csi_cluster_activity_wide),
        col = color,
        name = "mean activity",
        cluster_columns = FALSE,
        show_row_names = TRUE, show_column_names = TRUE
    )
    p1 <- ggplotify::as.ggplot(p)
    ggsave(filename = str_glue("{od}/Regulon_module_activity.pdf"), height = 4, width = 3, plot = p1)
    return(list(merged_info = merged_info, csi_cluster_activity_wide = csi_cluster_activity_wide))
    # cell_types <- unique(metadata$cell_type)
    # regulons <- unique(clusters_df$regulon)
    # regulonAUC_sub <- regulonAUC@assays@data@listData$AUC
    # regulonAUC_sub <- regulonAUC_sub[regulons, ]
    # csi_activity_matrix_list <- list()
    # csi_cluster_activity <- data.frame(
    #     csi_cluster = c(), mean_activity = c(),
    #     cell_type = c()
    # )
    # for (ct in cell_types) {
    #     cell_type_aucs <- rowMeans(regulonAUC_sub[, rownames(subset(
    #         metadata,
    #         cell_type == ct
    #     ))])
    #     cell_type_aucs_df <- data.frame(
    #         regulon = names(cell_type_aucs),
    #         activtiy = cell_type_aucs, cell_type = ct
    #     )
    #     csi_activity_matrix_list[[ct]] <- cell_type_aucs_df
    # }
    # for (ct in names(csi_activity_matrix_list)) {
    #     for (cluster in unique(clusters_df$csi_cluster)) {
    #         csi_regulon <- subset(clusters_df, csi_cluster ==
    #             cluster)
    #         csi_regulon_activtiy <- subset(
    #             csi_activity_matrix_list[[ct]],
    #             regulon %in% csi_regulon$regulon
    #         )
    #         csi_activtiy_mean <- mean(csi_regulon_activtiy$activtiy)
    #         this_cluster_ct_activity <- data.frame(
    #             csi_cluster = cluster,
    #             mean_activity = csi_activtiy_mean, cell_type = ct
    #         )
    #         csi_cluster_activity <- rbind(
    #             csi_cluster_activity,
    #             this_cluster_ct_activity
    #         )
    #     }
    # }
    # csi_cluster_activity[is.na(csi_cluster_activity)] <- 0
    # csi_cluster_activity_wide <- tidyr::pivot_wider(data = csi_cluster_activity, names_from = "cell_type", values_from = "mean_activity") %>%
    #     column_to_rownames("csi_cluster")
}