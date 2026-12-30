#' @TODO 绘制KM曲线
#' @title ### 绘制KM曲线
#' @description 根据给定的数据绘制KM曲线
#' @param data 数据框，包含时间、状态以及分组列
#' @param timecol 字符串，生存时间对应的列名
#' @param statuscol 字符串，生存状态对应的列名
#' @param groupcol 字符串，分组列名
#' @param xlab 字符串，生存曲线x轴坐标，默认为"days"
#' @param color_fun 字符向量，用于不同分组的颜色
#' >color_fun1
#' "#377EB8" "#E41A1C" "#4DAF4A" "#FF7F00" "#984EA3" "#F781BF" "#A65628"
#' @param conf.int 是否输出置信区间
#' @param od 字符串，结果输出路径
#' @param title 字符串，主标题名字
#' @export
#' @examples km_plot(data = train_data$data_clinical, timecol = "time", statuscol = "status", groupcol = "histological_grade", color_fun = color_fun1,
#'                   xlab = "days", od = od, conf.int = FALSE, title = "TCGA")
#' @author *CY*
#'
km_plot <- function(data = NULL, timecol = "time", statuscol = "status", groupcol = "Score", color_fun = color_fun1,
                    xlab = "days", od = getwd(), conf.int = FALSE, title = NULL) {
    if (!dir.exists(od)) {
        dir.create(od, recursive = TRUE)
    }
    library(survival)
    library(survminer)
    # 重命名
    data <- data %>% as.data.frame() %>% dplyr::select(all_of(c(timecol, statuscol, groupcol)))
    colnames(data)[colnames(data) == timecol] <- "time"
    colnames(data)[colnames(data) == statuscol] <- "status"
    colnames(data)[colnames(data) == groupcol] <- "Group"
    # 过滤生存信息不全的样本
    data <- data %>%
        mutate(time = as.numeric(time), status = as.numeric(status)) %>%
        filter(time > 0 & status != "" & status != "NA" & !is.na(Group) & Group != "[Not Available]")
    # 判断分组
    group_num <- length(unique(data$Group))
    if (group_num >= 2) {
        data_plot <- survfit(Surv(time, status) ~ Group, data = data)
        data_survdiff <- survdiff(Surv(time, status) ~ Group, data = data)
        pvalue <- 1 - pchisq(data_survdiff$chisq, length(data_survdiff$n) - 1)
        if (group_num > 2) {
            if (pvalue < 0.001) {
                pval <- "p < 0.001"
            } else {
                pval <- paste0("p = ", sprintf("%.4f", pvalue))
            }
            fontsize <- 2
            res <- data.frame(pvalue = pvalue, HR = NA, lower95 = NA, upper95 = NA)
        } else {
            HR <- (data_survdiff$obs[2] / data_survdiff$exp[2]) / (data_survdiff$obs[1] / data_survdiff$exp[1])
            lower95 <- exp(log(HR) - qnorm(0.975) * sqrt(1 / data_survdiff$exp[1] + 1 / data_survdiff$exp[2]))
            upper95 <- exp(log(HR) + qnorm(0.975) * sqrt(1 / data_survdiff$exp[1] + 1 / data_survdiff$exp[2]))
            # 生存曲线中的标签
            if (pvalue < 0.001) {
                pval <- paste0("p < 0.001", "\n", "HR = ", sprintf("%.2f", HR), "\n", "95%CI (", sprintf("%.2f", lower95), "-", sprintf("%.2f", upper95), ")")
            } else {
                pval <- paste0("p = ", sprintf("%.4f", pvalue), "\n", "HR = ", sprintf("%.2f", HR), "\n", "95%CI (", sprintf("%.2f", lower95), "-", sprintf("%.2f", upper95), ")")
            }
            fontsize <- 4
            res <- data.frame(pvalue = pvalue, HR = HR, lower95 = lower95, upper95 = upper95)
        }
        p <- ggsurvplot(data_plot,
            data = data, conf.int = conf.int,
            pval = pval, conf.int.style = "step",
            legend = "top", legend.title = title,
            risk.table = "absolute", palette = color_fun, pval.size = 5,
            fontsize = fontsize,
            risk.table.y.text = FALSE, ncensor.plot = FALSE, xlab = xlab
        )
        if (group_num > 2) {
            p <- p + guides(color = guide_legend(nrow = 2))
        }
        pdf(file = str_glue("{od}/Figure_kmplot.pdf"), width = 5, height = 5)
        print(p, newpage = F)
        dev.off()
        return(res)
    } else {
        return(data.frame())
    }
}