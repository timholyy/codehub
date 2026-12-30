#' @TODO 根据cox结果绘制森林图
#' @title ### 根据提供的结果绘制森林图
#' @param outdir 输出目录
#' @param input 输入的cox分析结果，数据框，要求至少包含signature、pvalue、HR、lower95、upper95五列
#' @param plotN  绘制的条目数
#' @param h 绘图高度
#' @param w 绘图宽度
#' @param dataset 字符串，用于文件命名
#' @param signaturecol signature对应列名
#' @param pvaluecol pvalue对应列名
#' @param HRcol HR对应列名
#' @param lower95col 同上
#' @param upper95col 同上
#' @return NULL
#' @examples
#' @author *CY*
#'
forest_plot <- function(
    outdir = NULL,
    input = NULL,
    plotN = 20,
    dataset = NULL,
    h = 8,
    w = 8,
    signaturecol = "gene",
    pvaluecol = "pvalue",
    HRcol = "HR",
    lower95col = "Low 95%CI",
    upper95col = "High 95%CI") {
    if (!dir.exists(outdir)) {
        dir.create(outdir)
    }
    suppressPackageStartupMessages(library(forestplot))
    suppressPackageStartupMessages(library(tidyverse))
    colnames(input)[colnames(input) == pvaluecol] <- "pvalue"
    colnames(input)[colnames(input) == HRcol] <- "HR"
    # input <- input %>%
    #     mutate(HR = ifelse(HR > 10, 10, HR))
    # input <- input %>% dplyr::mutate(pvalue = all_of(pvaluecol), HR = all_of(HRcol))
    if (plotN > nrow(input)) {
        plotdat <- input %>% dplyr::arrange(HR)
    } else {
        plotdat <- input %>%
            dplyr::arrange(pvalue) %>%
            head(., n = plotN) %>%
            dplyr::arrange(HR)
    }
    x.min <- floor(min(plotdat[, lower95col]))
    if (max(plotdat[, upper95col]) > 10) {
        x.max <- 10
    } else {
        x.max <- ceiling(max(plotdat[, upper95col]))
    }
    tabletext_sign <- as.character(plotdat[, signaturecol]) # name
    tabletext_pvalue <- ifelse(plotdat[, "pvalue"] < 0.001, "< 0.001", sprintf("%.3f", plotdat[, "pvalue"]))
    # tabletext_pvalue <- round(as.numeric(plotdat[, pvaluecol]), 3) # pvalue
    tabletext_hr <- sprintf("%s(%s-%s)", sprintf("%.2f", plotdat[, "HR"]), sprintf("%.2f", plotdat[, lower95col]), sprintf("%.2f", plotdat[, upper95col]))
    # tabletext_hr <- sprintf("%s(%s-%s)", round(as.numeric(plotdat[, HRcol]), 2), round(as.numeric(plotdat[, lower95col]), 2), round(as.numeric(plotdat[, upper95col]), 2))
    tmp <- cbind(tabletext_sign, tabletext_pvalue, tabletext_hr)
    tabletext <- rbind(c("Variable", "Pvalue", "Hazard Ratio (95% CI)"), c("", "", ""), tmp)
    p <- forestplot(
        labeltext = tabletext,
        mean = c(NA, NA, round(plotdat[, "HR"], 2)),
        lower = c(NA, NA, round(plotdat[, lower95col], 2)),
        upper = c(NA, NA, round(plotdat[, upper95col], 2)),
        boxsize = 0.4,
        graph.pos = 3,
        graphwidth = unit(0.4, "npc"),
        fn.ci_norm = "fpDrawDiamondCI", # 点的性状，fpDrawNormalCI方块，fpDrawDiamondCI菱形，fpDrawCircleCI圆形
        col = fpColors(box = "firebrick3", lines = "black", zero = "black"),
        lwd.ci = 2, ci.vertices.height = 0.1, ci.vertices = TRUE,
        zero = 1,
        lwd.zero = 2,
        # pch = 16,
        grid = T,
        lwd.xaxis = 2,
        # title="Hazard Ratio",
        xlab = "", #
        clip = c(-Inf, 6),
        xticks = c(x.min, x.max),
        colgap = unit(0.5, "cm"),
        txt_gp = fpTxtGp(ticks = gpar(cex = 1.3)),
        new_page = FALSE
    )
    export(name = paste0("_", dataset, "_signature_cox_forest"), w = w, h = h, p = p, outdir = outdir)
    return(NULL)
}
