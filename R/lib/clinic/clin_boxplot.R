#' @TODO 不同临床特征分组下的score分布
#' @title ### 不同临床特征分组下的score分布
#' @param outdir 结果输出路径
#' @param clin 样本临床信息，包含sample列并且sample列与exp列名是一致的
#' @param Score 得分
#' @param dataset 数据集名称
#' @param clintype 临床特征类型，可以多个
#' @param ncol 最终图片展示的行数
#' @param nrow 最终图片展示的列数
#' @param color_fun 样本高低分组的颜色
#' @return NULL
#' @examples clin_boxplot(outdir = out_dir, clin = data_clin_surv, Score = model_res$Score, clintype = c("Stage","Age","Gender"), ncol = 3, nrow = 1, dataset = "TCGA", color_fun = color_fun1)
#' @author *CY*
#'
clin_boxplot <- function(outdir = NULL, clin = NULL, Score = NULL, clintype = NULL, ncol = NULL, nrow = NULL, dataset = NULL, color_fun = NULL) {
    if (!dir.exists(outdir)) {
        dir.create(outdir)
    }
    colnames(Score) < "Score"
    library(ggplot2)
    library(ggpubr)
    plotpic <- list()
    n <- 0
    infor <- Score %>%
        as.data.frame() %>%
        rownames_to_column(., "sample") %>%
        merge(., clin[, c("sample", clintype)])
    for (i in clintype) {
        gg <- infor[, c(i, "Score")]
        gg <- gg[order(gg[, 1]), ]
        index <- which(gg[, 1] %in% c(NA, ""))
        if (length(index) > 0) {
            gg <- gg[-index, ]
        }
        n <- n + 1
        plotpic[[n]] <- ggboxplot(gg, x = i, y = "Score", fill = i) + stat_compare_means() + xlab("") + ylab("Score") +
            scale_fill_manual(values = color_fun)
    }
    p <- ggarrange(plotlist = plotpic, ncol = ncol, nrow = nrow)
    export(name = paste0("_", dataset, "_clingroup_score"), w = ncol * 6, h = nrow * 6, p = p, outdir = outdir)
}
