#' @TODO 绘制km曲线
#' @title ### 绘制km曲线
#' @param input 输入数据矩阵，包含生存数据以及特征列
#' @param od 结果输出路径
#' @param feat_col 字符串向量，特征列
#' @param time_col 生存时间对应的列名
#' @param status_col 生存状态对应的列名
#' @param color_fun 字符向量，用于绘图的颜色向量
#' >color_fun1
#' "#377EB8" "#E41A1C" "#4DAF4A" "#FF7F00" "#984EA3" "#F781BF" "#A65628"
#' @param print_fig 逻辑值，是否输出图片，默认不输出
#' @param xlab 字符串，生存曲线x轴坐标
#' @param plot_title 生存曲线标题，默认为NULL
#' @return *list*, 包含2个元素：
#' - `km_plot` km曲线列表
#' - `km_res` km曲线统计结果
#' @examples
#' @author *CY*
#'
plot_km <- function(input = NULL, od = getwd(), feat_col = NULL, time_col = "time", status_col = "status", color_fun = color_fun1, 
    print_fig = FALSE, xlab = "days", plot_title = NULL) {
    check_dir(od)
    if(print_fig){check_dir(str_glue("{od}/single/"))}
    pacman::p_load(rlang, magrittr, tidyverse, survival, survminer)
    intersect_feat <- Reduce(intersect, list(feat_col, colnames(input)))
    if (length(intersect_feat) > 0) {
        input %<>% dplyr::select(any_of(c(intersect_feat, time_col, status_col))) %>%
            dplyr::rename(time = all_of(time_col), status = all_of(status_col)) %>%
            filter(time > 0 & status != "" & status != "NA") %>%
            as.data.frame()
        # 循环生成单个km曲线
        single_km_res <- lapply(intersect_feat, function(x) {
            dat <- cbind.data.frame(time = input$time, status = input$status, group = input[, x])
            if (length(unique(dat$group)) > 1) {
                data_plot <- survfit(Surv(time, status) ~ group, data = dat)
                data_survdiff <- survdiff(Surv(time, status) ~ group, data = dat)
                pvalue <- 1 - pchisq(data_survdiff$chisq, length(data_survdiff$n) - 1)
                if (length(unique(na.omit(dat$group))) == 2) {
                    HR <- (data_survdiff$obs[2] / data_survdiff$exp[2]) / (data_survdiff$obs[1] / data_survdiff$exp[1])
                    lower95 <- exp(log(HR) - qnorm(0.975) * sqrt(1 / data_survdiff$exp[1] + 1 / data_survdiff$exp[2]))
                    upper95 <- exp(log(HR) + qnorm(0.975) * sqrt(1 / data_survdiff$exp[1] + 1 / data_survdiff$exp[2]))
                    if (pvalue < 0.001) {
                        pval <- paste0("p < 0.001", "\n", "HR = ", round(HR, 2), "\n", "95%CI (", round(lower95, 2), "-", round(upper95, 2), ")")
                    } else {
                        pval <- paste0("p = ", round(pvalue, 4), "\n", "HR = ", round(HR, 2), "\n", "95%CI (", round(lower95, 2), "-", round(upper95, 2), ")")
                    }
                    tables_height <- 0.2 # 生存曲线中表的比例
                    res <- data.frame(variable = x, pvalue = pvalue, HR = HR, lower95 = lower95, upper95 = upper95)
                } else {
                    if (pvalue < 0.001) {
                        pval <- "p < 0.001"
                    } else {
                        pval <- paste0("p = ", round(pvalue, 4))
                    }
                    tables_height <- 0.3
                    res <- data.frame(variable = x, pvalue = pvalue, HR = NULL, lower95 = NULL, upper95 = NULL)
                }
                # 画图
                surv_plot <- ggsurvplot(data_plot,
                    data = dat, conf.int = FALSE, pval = pval,
                    title = plot_title,
                    conf.int.style = "step", legend = "top", legend.title = x,
                    tables.theme = theme_cleantable(), tables_height = tables_height,
                    risk.table = "absolute", palette = color_fun, pval.size = 5,
                    risk.table.y.text = FALSE, ncensor.plot = FALSE, xlab = xlab
                ) + ggplot2::guides(color = guide_legend(nrow = 2))
                p <- ggarrange(surv_plot$plot, surv_plot$table, ncol = 1, align = "v", heights = c(0.75, tables_height))
                if (print_fig) {
                    ggsave(filename = str_glue("{od}/single/{x}.pdf"), plot = p, width = 4.8, height = 4.5)
                }
                return(list(kmplot = surv_plot, res = res))
            } else {
                return()
            }
        })
        names(single_km_res) <- intersect_feat
        # 分别提取统计和画图结果
        km_plot <- lapply(intersect_feat, function(x) single_km_res[[x]]$kmplot)
        names(km_plot) <- intersect_feat
        km_res <- map_dfr(intersect_feat, function(x) single_km_res[[x]]$res)
        # 如果存在的特征数目小于20则合并绘图
        if (length(intersect_feat) <= 20 & length(intersect_feat) > 1) {
            row_n <- case_when(
                between(length(intersect_feat), 1, 5) ~ 1,
                between(length(intersect_feat), 6, 10) ~ 2,
                between(length(intersect_feat), 11, 15) ~ 3,
                between(length(intersect_feat), 16, 20) ~ 4
            )
            col_n <- ceiling(length(intersect_feat) / row_n)
            p <- survminer::arrange_ggsurvplots(km_plot, newPage = F, nrow = row_n, ncol = col_n)
            ggsave(filename = str_glue("{od}/Figure_merge_km.pdf"), plot = p, w = col_n * 5, h = row_n * 5)
        }
        return(list(km_plot = km_plot, km_res = km_res))
    } else {
        message("特征列不存在")
        return()
    }
}
# source("/Pub/Users/cuiye/RCodes/SimbaCode/FileManipulate/check_dir.R")
# source("/Pub/Users/cuiye/RCodes/UserCode/newlover/color_fun.R")