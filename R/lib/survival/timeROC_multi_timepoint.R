#' @TODO 计算AUC
#' @title ### 计算AUC
#' @param input 输入数据矩阵，包含生存数据以及特征列
#' @param od 结果输出路径
#' @param feat_col 字符串向量，用于分析的特征列，只能有一个
#' @param time_col 生存时间对应的列名
#' @param status_col 生存状态对应的列名
#' @param time_points 数值向量，计算的时间点，以年为单位；比如0.5,1,2等，可以一个也可以多个
#' @param surtime_unit time_points转换成时间单位天的刻度，比如年转换成天则365
#' @param color_fun 字符向量，用于绘图的颜色向量
#' >color_fun1
#' "#377EB8" "#E41A1C" "#4DAF4A" "#FF7F00" "#984EA3" "#F781BF" "#A65628"
#' @param iid 是否计算误差
#' @return *list*, 包含2个元素：
#' - `roc_model` 输入的signature（在exp中存在）的单因素结果
#' - `p` ROC曲线图
#' @examples timeROC_multi_timepoint(input = data_infor, od = od, feat_col = "Score", time_col = "OS.Time", status_col = "OS.Status", time_points = c(1, 2, 3, 4, 5))
#' @author *CY*
#'
timeROC_multi_timepoint <- function(input = NULL, od = getwd(), feat_col = NULL, time_col = "time", status_col = "status",
                                    time_points = c(1, 3, 5), surtime_unit = 365, iid = FALSE, color_fun = color_fun3) {
    check_dir(od)
    pacman::p_load(rlang, magrittr, tidyverse, timeROC, survival)
    if (any(colnames(input) == feat_col)) {
        input %<>% select(any_of(c(feat_col, time_col, status_col))) %>%
            rename(time = all_of(time_col), status = all_of(status_col)) %>% 
            filter(time > 0 & status != "" & status != "NA") %>%
            as.data.frame()
        dat <- cbind.data.frame(time = input$time, status = input$status, value = input[, feat_col])
        roc_model <- timeROC(
            T = dat$time, # 事件时间
            delta = dat$status, # 事件状态. 删失数据编码为0.
            marker = dat$value, # 计算ROC的biomaker，默认是marker值越大，事件越可能发生；反之的话，前面加-号
            cause = 1, # 所关心的事件结局。没有竞争风险（Without competing risks）中，必须是非删失数据的编码方式，一般为1。
            weighting = "marginal", # 计算方法，默认是weighting="marginal"，KM模型；weighting="cox" 和weighting="aalen"分别为COX模型和additive Aalen 模型。
            times = time_points * surtime_unit,
            other_markers = NULL, # 矩阵形式输入，可多个marker，类似协变量
            ROC = TRUE,
            iid = FALSE # 默认值iid = FALSE。iid = TRUE 才会保存置信区间，但是样本量大了后，耗时耗资源。
        )
        # 空白画板
        p <- ggplot() +
            geom_abline(slope = 1, intercept = 0, color = "grey", size = 1, linetype = 2) +
            egg::theme_article() +
            theme(plot.background = element_rect(fill = "white")) +
            theme(
                axis.text.x = element_text(face = "plain", size = 12, color = "black"),
                axis.text.y = element_text(face = "plain", size = 12, color = "black"),
                axis.title.x = element_text(face = "plain", size = 14, color = "black"),
                axis.title.y = element_text(face = "plain", size = 14, color = "black")
            )
        # 循环添加ROC曲线以及AUC值
        for (i in 1:length(time_points)) {
            roc_plotdata <- data.frame(FP = roc_model$FP[, i], TP = roc_model$TP[, i])
            auc_anno <- sprintf("AUC at %s year = %s", time_points[i], sprintf("%.3f", roc_model$AUC[[i]]))
            y_position <- .05 + (length(time_points) - i) * 0.06 # 标签的y轴坐标
            p <- p + geom_line(mapping = aes(x = FP, y = TP), data = roc_plotdata, size = 1.2, color = color_fun[i]) +
                annotate(geom = "line", x = c(0.5, 0.54), y = y_position, colour = color_fun[i], size = 1.2) +
                annotate("text", x = 0.55, y = y_position, size = 5, label = auc_anno, color = "black", hjust = "left")
        }
        ggsave(filename = str_glue("{od}/Figure_ROC.pdf"), plot = p, width = 6, height = 6)
        return(list(roc_model = roc_model, p = p))
    }else{
        message("特征列不存在")
        return()
    }
}
# source("/Pub/Users/cuiye/RCodes/SimbaCode/FileManipulate/check_dir.R")
# source("/Pub/Users/cuiye/RCodes/UserCode/newlover/color_fun.R")