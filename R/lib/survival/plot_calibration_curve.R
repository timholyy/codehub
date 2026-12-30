#' @TODO 绘制校准曲线
#' @title ### 绘制校准曲线
#' @param input 输入数据矩阵，包含生存数据以及特征列
#' @param od 结果输出路径
#' @param feat_col 字符串向量，特征列
#' @param time_col 生存时间对应的列名
#' @param status_col 生存状态对应的列名
#' @param time_points 数值向量，计算的时间点，以年为单位；比如0.5,1,2等，可以一个也可以多个
#' @param surtime_unit time_points转换成时间单位天的刻度，比如年转换成天则365
#' @return
#' @examples
#' @author *CY*
#'
plot_calibration_curve <- function(input = NULL, od = getwd(), feat_col = NULL, time_col = "time", status_col = "status",
                                   time_points = c(1, 3, 5), surtime_unit = 365, h = 4, w = 6, time_type = "OS", color_fun = color_fun3) {
    check_dir(od)
    pacman::p_load(tidyverse, magrittr, rms)
    intersect_feat <- Reduce(intersect, list(feat_col, colnames(input)))
    if (length(intersect_feat) > 0) {
        input %<>% dplyr::select(any_of(c("sample", intersect_feat, time_col, status_col))) %>%
            dplyr::rename(time = all_of(time_col), status = all_of(status_col)) %>%
            filter(time > 0 & status != "" & status != "NA") %>%
            as.data.frame()
        dd  <<- datadist(input)
        options(datadist = "dd")
        set.seed(123456)
        m_num <- sample(as.integer(nrow(input) / 4):as.integer(nrow(input) / 3), 1) # m大于四分之一样本数，小于三分之一样本数
        cal_res_list <- lapply(1:length(time_points), function(x) {
            cox_model <- as.formula(paste0("Surv(time, status) ~", paste0(intersect_feat, collapse = "+"))) %>%
                cph(formula = ., data = input, x = T, y = T, surv = T, time.inc = time_points[x] * surtime_unit)
            cal_res <- rms::calibrate(cox_model, cmethod = "KM", method = "boot", u = time_points[x] * surtime_unit, m = m_num, B = 100)
            # 单图
            pdf(file = str_glue("{od}/Figure_{time_points[x]}year_calibrate.pdf"), height = h, width = w)
            par(mar = c(7, 5, 1, 1), cex = 0.75)
            plot(cal_res,
                lwd = 2, lty = 1, xlim = c(0, 1), ylim = c(0, 1), xlab = str_glue("Nomogram-prediced {time_type} (%)"), ylab = str_glue("Observed {time_type} (%)"),
                errbar.col = color_fun[x], col = color_fun[x], cex.lab = 1.2, cex.axis = 1.2, cex.main = 1.2, cex.sub = 0.4
            )
            legend("topleft", legend = paste0(time_points[x], " year"), col = color_fun[x], lwd = 3, cex = 1.2, bty = "n")
            dev.off()
            return(cal_res)
        })
        # 整合绘图
        legend_text <- as.character()
        pdf(file = str_glue("{od}/Figure_merge_calibrate.pdf"), height = h, width = w)
        par(mar = c(7, 5, 1, 1), cex = 0.75)
        for (i in 1:length(time_points)) {
            if (i == 1) {
                add <- F
            } else {
                add <- T
            }
            plot(cal_res_list[[i]],
                lwd = 2, lty = 1, xlim = c(0, 1), ylim = c(0, 1), xlab = str_glue("Nomogram-prediced {time_type} (%)"), ylab = str_glue("Observed {time_type} (%)"),
                errbar.col = color_fun[i], col = color_fun[i], cex.lab = 1.2, cex.axis = 1.2, cex.main = 1.2, cex.sub = 0.4, add = add
            )
            legend_text <- append(legend_text, paste0(time_points[i], " year"))
        }
        legend("topleft", legend = legend_text, col = color_fun, lwd = 3, cex = 1.2, bty = "n")
        dev.off()
    } else {
        message("特征列不存在")
    }
    return(NULL)
}
