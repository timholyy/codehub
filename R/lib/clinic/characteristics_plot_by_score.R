#' @TODO 根据样本得分信息，计算样本特征值与得分的相关性
#' @title ### 根据样本得分信息，计算样本特征值与得分的相关性
#' @description 相关性热图、点图、相关性散点图
#' @param characteristics_score 矩阵或者数据框，第一列是Sample，其它列为特征值
#' > head(characteristics_score)
#' Sample   Bcells    CAFs CD4_Tcells CD8_Tcells Endothelial Macrophages  NKcells
#' TCGA-E… 0.00765 0.0267       0.132     0.0493      0.126      0.00572 1.11e- 8
#' TCGA-H… 0.0147  0.0115       0.261     0.0813      0.0579     0.00695 1.01e- 9
#' TCGA-Y… 0.00648 0.0176       0.130     0.0414      0.0472     0.00267 5.15e-10
#' @param Score 样本得分信息，数据框，行名为样本，只提取第一列的信息作为得分值
#' > head(Score)
#'                 Score
#' TCGA-EJ-5519-01A     1.34
#' TCGA-HC-7211-01A     2.56
#' TCGA-Y6-A8TL-01A     1.83
#' TCGA-EJ-5504-01A     3.2
#' TCGA-HC-8265-01A     4.63
#' TCGA-VN-A88O-01A     9.23
#' @param Score_lab 字符串，得分轴（x 轴）显示的标签，默认"Score"（合并自 Jot 的 v_ 版本参数 Scorelab）
#' @param outdir 向量，结果输出路径
#' @param type 字符串，用于结果文件的命名
#' @param cor_method 字符串，相关性方法，默认spearman
#' @return NULL
#' @examples characteristics_plot_by_score(characteristics_score = immune_score_res[[x]], Score = Score, outdir = outdir, type = x)
#' @author *CY*
#'
characteristics_plot_by_score <- function(characteristics_score = NULL, Score = NULL, Score_lab = "Score", outdir = NULL, type = NULL, cor_method = "spearman") {
    suppressPackageStartupMessages(library(tidyverse))
    suppressPackageStartupMessages(library(magrittr))
    mkdir(outdir)
    suppressPackageStartupMessages(library(ComplexHeatmap))
    over_sam <- intersect(characteristics_score$Sample, rownames(Score))
    if (length(over_sam) == 0) {
        message("The number of intersections is 0")
    }
    characteristics_score <- characteristics_score %>% dplyr::filter(Sample %in% over_sam)
    Score <- as.matrix(Score)[over_sam, 1] %>%
        as.data.frame() %>%
        dplyr::rename(Score = ".")
    infor <- Score %>%
        as.data.frame() %>%
        rownames_to_column(var = "Sample") %>%
        merge(., characteristics_score)
    characteristics_list <- characteristics_score %>%
        dplyr::select(-Sample) %>%
        colnames()
    # 计算相关性
    cor_res <- psych::corr.test(infor %>% dplyr::select(-Sample), method = cor_method, adjust = "BH")
    cor_r <- cor_res$r
    cor_p <- cor_res$p
    write.table(cor_r, file = sprintf("%s/SupplementaryTable_%s_Score_cor_r.txt", outdir, type), sep = "\t", col.names = TRUE, row.names = TRUE, quote = FALSE)
    write.table(cor_p, file = sprintf("%s/SupplementaryTable_%s_Score_cor_p.txt", outdir, type), sep = "\t", col.names = TRUE, row.names = TRUE, quote = FALSE)
    cor_text <- apply(cor_p, 2, function(x) {
        return(cut(x, breaks = c(0, 0.0001, 0.001, 0.01, 0.05, 1), labels = c("****", "***", "**", "*", "")))
    })
    rownames(cor_text) <- rownames(cor_p)
    cor_text[is.nan(cor_text)] <- ""
    cor_text[is.na(cor_text)] <- ""

    # 图1：相关性热图
    lgd <- Legend(
        labels = c("ns", "<=0.05", "<=0.01", "<=0.001", "<=0.0001"),
        title = "Pvalue", size = 0.8,
        type = "points",
        background = "white",
        pch = c(" ", "*", "**", "***", "****"),
        border = "black",
        grid_width = unit(1, "cm"),
        title_position = "topcenter"
    )
    plotdata <- cor_r
    plotdata[is.na(plotdata)] <- 0
    col_fun <- circlize::colorRamp2(c(-1, 0, 1), c("blue", "white", "red"))
    # rownames(plotdata) <- swr(rownames(plotdata))
    # colnames(plotdata) <- swr(colnames(plotdata))
    p <- Heatmap(plotdata,
        col = col_fun, cluster_rows = TRUE, cluster_columns = TRUE,
        column_names_side = "bottom", row_names_side = "right",
        show_heatmap_legend = TRUE, name = sprintf("%s\ncorrelation", cor_method), column_names_rot = 90,
        cell_fun = function(j, i, x, y, width, height, fill) {
            grid.text(cor_text[i, j], x, y, gp = gpar(fontsize = 10))
        }
    ) %>%
        draw(., merge_legend = T, heatmap_legend_side = "right", annotation_legend_list = lgd) %>%
        grid.grabExpr() %>%
        ggplotify::as.ggplot()
    w <- nrow(plotdata) * 0.23 + 4.5
    h <- nrow(plotdata) * 0.2 + 4
    export(outdir = outdir, name = sprintf("_%s_score_corheatmap", type), w = w, h = h, p = p)

    # 图2：特征点图（图1的另外一种展示形式）
    cor_df <- data.frame(cor_r = cor_r[, "Score"], cor_p = cor_p[, "Score"]) %>%
        t() %>%
        as.data.frame() %>%
        dplyr::select(-Score) %>%
        t() %>%
        as.data.frame() %>%
        rownames_to_column(var = "signature") %>%
        mutate(
            correlation = case_when((cor_p < 0.05 & cor_r > 0) ~ "pos", (cor_p < 0.05 & cor_r < 0) ~ "neg", (cor_p >= 0.05) ~ "none"),
            abscor = abs(cor_r)
        )
    library(ggrepel)
    p1 <- ggplot(data = cor_df, mapping = aes(x = cor_r, y = -log10(cor_p))) +
        geom_point(mapping = aes(color = correlation, size = abscor)) +
        theme_bw() +
        labs(x = sprintf("%s correlation", cor_method), y = "-log10(pvalue)") +
        theme(
            panel.grid = element_blank()
        ) +
        scale_color_manual(values = c("pos" = "#E41A1C", "neg" = "#377EB8", "none" = "grey")) +
        guides(size = guide_legend(title = "|correlation|"), color = guide_legend(title = ""))
    if (nrow(cor_df) > 40) {
        p <- p1 + geom_text_repel(
            data = cor_df %>% dplyr::filter(correlation %in% c("pos", "neg")), aes(x = cor_r, y = -log10(cor_p), label = signature),
            size = 3, box.padding = unit(0.5, "lines"), segment.color = "black", show.legend = FALSE
        )
    } else {
        p <- p1 + geom_text_repel(
            data = cor_df, aes(x = cor_r, y = -log10(cor_p), label = signature),
            size = 3, box.padding = unit(0.5, "lines"), segment.color = "black", show.legend = FALSE
        )
    }
    export(outdir = outdir, name = sprintf("_%s_score_corpoint", type), w = 7, h = 6, p = p)
    # 图3：相关性散点图
    characteristics_list <- characteristics_score %>%
        dplyr::select(-Sample) %>%
        colnames()
    cor_dot_piclist <- lapply(characteristics_list, function(i) {
        data <- infor
        colnames(data)[colnames(data) == i] <- "value"
        pic <- ggplot(data = data, aes(x = Score, y = value)) +
            geom_point(color = "#377EB8") +
            geom_smooth(method = "lm", col = "#E41A1C") +
            ggpubr::stat_cor(method = cor_method) +
            labs(x = Score_lab, y = "", title = i) +
            theme_bw() +
            theme(
                panel.grid = element_blank(), plot.title = element_text(hjust = 0.5)
            )
        return(pic)
    })
    nrow_used <- case_when(
        between(length(characteristics_list), 1, 4) ~ 1,
        between(length(characteristics_list), 5, 8) ~ 2,
        between(length(characteristics_list), 9, 12) ~ 3,
        between(length(characteristics_list), 13, 16) ~ 4,
        between(length(characteristics_list), 17, 20) ~ 5,
        length(characteristics_list) > 21 ~ 6
    )
    w <- ceiling(length(characteristics_list) / nrow_used) * 3
    h <- nrow_used * 3
    p <- cowplot::plot_grid(plotlist = cor_dot_piclist, nrow = nrow_used)
    export(outdir = outdir, name = sprintf("_%s_score_cordot", type), w = w, h = h, p = p)
    #
    combine_res <- merge(cor_r %>% as.data.frame() %>% rownames_to_column("variable1") %>% pivot_longer(
        cols = -variable1,
        names_to = "variable2",
        values_to = "cor"
    ) %>% filter(variable1 != variable2), cor_p %>% as.data.frame() %>% rownames_to_column("variable1") %>% pivot_longer(
        cols = -variable1,
        names_to = "variable2",
        values_to = "pvalue"
    ) %>% filter(variable1 != variable2), by = c("variable1", "variable2"))
    return(combine_res)
}
