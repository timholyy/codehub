#' @TODO 绘制不同cell_type的RSS rank图
#' @title ### 绘制不同cell_type的RSS rank图
#' @param rss rss矩阵
#' @param cell_type_select 字符，如果为'all'则画全部分组的图，如果指定分组名，则只画指定分组图
#' @param top_genes 数值，显示top n的名字
#' @return ggplot对象
#' @examples
#' @author *CY*
#'
plot_rss_ranking <- function(rss = NULL, cell_type_select = "all", ggrepel_force = 1, ggrepel_point_padding = 0.2, top_genes = 10) {
    rss_df <- rss %>%
        as.data.frame() %>%
        rownames_to_column("regulon") %>%
        pivot_longer(data = ., cols = -regulon, values_to = "RSS", names_to = "cell_type")
    # if (plot_extended == TRUE) {
    #     rss_df <- rss_df %>% subset(grepl("extended", regulon))
    # } else if (plot_extended == FALSE) {
    #     rss_df <- rss_df %>% subset(!grepl("extended", regulon))
    # }
    library(ggplot2)
    library(ggrepel)
    if (cell_type_select == "all") {
        rss_df_sub <- rss_df %>%
            group_by(cell_type) %>%
            mutate(rank = order(order(RSS,
                decreasing = TRUE
            )))
        p <- ggplot(rss_df_sub, aes(rank, RSS, label = regulon)) +
            geom_point(color = "grey20", size = 1) +
            geom_point(data = subset(rss_df_sub, rank <= top_genes), color = "red", size = 1) +
            theme_bw(12.5) +
            theme(
                panel.grid = element_blank(),
                axis.text = element_text(color = "black")
            ) +
            geom_text_repel(
                data = subset(rss_df_sub, rank <= top_genes), force = ggrepel_force,
                point.padding = ggrepel_point_padding
            ) +
            labs(x = "Regulon", y = "RSS", title = NULL) +
            facet_wrap(~cell_type)
    } else if (cell_type_select != "all") {
        rss_df_sub <- rss_df %>%
            subset(cell_type == cell_type_select) %>%
            arrange(desc(RSS))
        rss_df_sub <- rss_df_sub %>% mutate(rank = as.numeric(rownames(rss_df_sub)))
        p <- ggplot(rss_df_sub, aes(rank, RSS, label = regulon)) +
            geom_point(color = "grey20", size = 1) +
            geom_point(data = subset(rss_df_sub, rank <= top_genes), color = "red", size = 1) +
            theme_bw(12.5) +
            theme(
                panel.grid = element_blank(),
                axis.text = element_text(color = "black")
            ) +
            geom_text_repel(data = subset(rss_df_sub, rank <= top_genes), force = ggrepel_force, point.padding = ggrepel_point_padding) +
            labs(x = "Regulon", y = "RSS", title = cell_type_select)
    }
    return(p)
}