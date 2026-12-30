#' @TODO 根据CSI矩阵划分regulon modules并进行可视化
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
plot_csi_modules <- function(csi_df = NULL, nclust = 6, font_size_regulons = 2, od = getwd(), color = viridis::viridis(n = 10)) {
    # 长表转宽表
    csi_csi_wide <- tidyr::pivot_wider(data = csi_df, names_from = "regulon_2", values_from = "CSI") %>%
        column_to_rownames("regulon_1")
    suppressPackageStartupMessages(library(ComplexHeatmap))
    p <- ComplexHeatmap::Heatmap(as.matrix(csi_csi_wide),
        col = color,
        name = "CSI",
        row_split = nclust,
        column_split = nclust,
        row_names_gp = gpar(fontsize = font_size_regulons),
        clustering_method_rows = "ward.D2", # "ward.D", "ward.D2", "single", "complete", "average"
        clustering_method_columns = "ward.D2",
        clustering_distance_rows = "pearson", # euclidean
        clustering_distance_columns = "pearson",
        row_title_gp = gpar(fill = color_fun3, alpha = 0.5),
        column_title_gp = gpar(fill = color_fun3, alpha = 0.5),
        show_row_names = TRUE, show_column_names = FALSE
    )
    p1 <- ggplotify::as.ggplot(p)
    ggsave(filename = str_glue("{od}/Regulon_module.pdf"), height = 6, width = 8, plot = p1)
    # dev.off()
    ht <- ComplexHeatmap::draw(p)
    order_ht <- row_order(ht)
    # dev.off()
    clusters_df <- map_dfr(1:nclust, function(x) {
        df <- data.frame("regulon" = colnames(csi_csi_wide)[order_ht[[x]]], "csi_cluster" = x)
    })
    # clusters_df <- NULL
    return(clusters_df)
    # pdf(file = str_glue("{od}/Regulon_module2.pdf"), height = 6, width = 8)
    # ComplexHeatmap::pheatmap(as.matrix(csi_csi_wide),
    #     show_colnames = FALSE, color = color,
    #     cutree_cols = nclust, cutree_rows = nclust, fontsize_row = font_size_regulons,
    #     clustering_method = "ward.D2", # "ward.D", "ward.D2", "single", "complete", "average"
    #     cluster_cols = TRUE, cluster_rows = TRUE, treeheight_row = nclust,
    #     main = "tets",
    #     treeheight_col = nclust, clustering_distance_rows = "correlation", # euclidean
    #     clustering_distance_cols = "correlation"
    # )
    # dev.off()
}