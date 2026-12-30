#' @TODO 绘制不同临床特征分组间特征值（分组）的km曲线
#' @title ### 绘制不同临床特征分组间特征值（分组）的km曲线
#' @param input 输入数据矩阵，包含生存数据以及特征值列、临床特征列
#' @param od 结果输出路径
#' @param feat_col 字符串向量，绘制曲线的特征值列
#' @param clinical_feat_col 字符串向量，临床特征列
#' @param time_col 生存时间对应的列名
#' @param status_col 生存状态对应的列名
#' @param color_fun 字符向量，用于绘图的颜色向量
#' >color_fun1
#' "#377EB8" "#E41A1C" "#4DAF4A" "#FF7F00" "#984EA3" "#F781BF" "#A65628"
#' @param xlab 字符串，生存曲线x轴坐标
#' @return *list*, 包含2个元素：
#' - `km_plot` km曲线列表
#' - `km_res` km曲线统计结果
#' @examples
#' @author *CY*
#'
score_kmplot_by_clinicalGroup <- function(input = NULL, od = getwd(), feat_col = "Group", clinical_feat_col = c("Stage", "Age", "Sex"),
                                            time_col = "time", status_col = "status", color_fun = color_fun1, xlab = "days") {
    check_dir(od)
    pacman::p_load(rlang, magrittr, tidyverse, survival, survminer)
    intersect_clinical_feat <- Reduce(intersect, list(clinical_feat_col, colnames(input)))
    if (length(intersect_clinical_feat) > 0 & any(colnames(input) == feat_col)) {
        input %<>% dplyr::select(any_of(c(feat_col, intersect_clinical_feat, time_col, status_col))) %>%
            dplyr::rename(time = all_of(time_col), status = all_of(status_col)) %>%
            filter(time > 0 & status != "" & status != "NA") %>%
            as.data.frame()
        res <- map_dfr(intersect_clinical_feat, function(x) {
            clinical_feat_var <- na.omit(unique(input[, x])) # 临床特征的分组
            map_dfr(clinical_feat_var, function(y) {
                res <- plot_km(input = input[input[, x] == y, ], od = str_glue("{od}/{x}_{y}"), feat_col = feat_col, 
                    color_fun = color_fun, print_fig = TRUE, xlab = xlab, plot_title = str_glue("{x}:{y}"))
                return(res$km_res %>% mutate(type = y, clinical = x))
            })
        })
        return(res)
    } else {
        message("特征列不存在或者临床特征列不存在")
        return()
    }
}
# source("/Pub/Users/cuiye/RCodes/SimbaCode/SurvivalAnalysis/plot_km.R")
