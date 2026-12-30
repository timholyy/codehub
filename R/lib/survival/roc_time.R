# table第一列Time、第二列Status、第三列Score
roc_time <- function(
    time,
    status,
    score,
    times=c(1,3,5),
    method="marginal", # cox, aalen
    outdir=base::getwd(),
    time_unit=365,
    name="",
    w=6,
    h=6,
    palette=c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#666666")
){
    suppressPackageStartupMessages(library(timeROC))

    roc_model <- timeROC::timeROC(
        T = time,
        delta = status,
        marker = score,
        cause = 1,
        weighting = method,
        times = c(
            times[1] * time_unit,
            times[2] * time_unit,
            times[3] * time_unit
        ),
        ROC = TRUE,
        iid = FALSE
    )
    roc_plot <- data.frame(
        year1x = roc_model$FP[, 1], year1y = roc_model$TP[, 1],
        year2x = roc_model$FP[, 2], year2y = roc_model$TP[, 2],
        year3x = roc_model$FP[, 3], year3y = roc_model$TP[, 3]
    )
    AUC_anno_1 <- sprintf("AUC at %s year = %s", times[1], sprintf("%.3f", roc_model$AUC[[1]]))
    AUC_anno_2 <- sprintf("AUC at %s year = %s", times[2], sprintf("%.3f", roc_model$AUC[[2]]))
    AUC_anno_3 <- sprintf("AUC at %s year = %s", times[3], sprintf("%.3f", roc_model$AUC[[3]]))

    p <- ggplot(data = roc_plot) +
        geom_line(aes(x = year1x, y = year1y), size = 1.2, color = palette[1]) +
        geom_line(aes(x = year2x, y = year2y), size = 1.2, color = palette[2]) +
        geom_line(aes(x = year3x, y = year3y), size = 1.2, color = palette[3]) +
        geom_abline(slope = 1, intercept = 0, color = "grey", size = 1, linetype = 2) +
        egg::theme_article() +
        theme(plot.background = element_rect(fill = "white")) +
        annotate(geom = "line", x = c(0.5, 0.54), y = .17, colour = palette[1], size = 1.2) +
        annotate("text", x = 0.55, y = .17, size = 5, label = AUC_anno_1, color = "black", hjust = "left") +
        annotate(geom = "line", x = c(0.5, 0.54), y = .11, colour = palette[2], size = 1.2) +
        annotate("text", x = 0.55, y = .11, size = 5, label = AUC_anno_2, color = "black", hjust = "left") +
        annotate(geom = "line", x = c(0.5, 0.54), y = .05, colour = palette[3], size = 1.2) +
        annotate("text", x = 0.55, y = .05, size = 5, label = AUC_anno_3, color = "black", hjust = "left") +
        labs(x = "1-Specificity", y = "Sensitivity") +
        theme(
            axis.text.x = element_text(face = "plain", size = 12, color = "black"),
            axis.text.y = element_text(face = "plain", size = 12, color = "black"),
            axis.title.x = element_text(face = "plain", size = 14, color = "black"),
            axis.title.y = element_text(face = "plain", size = 14, color = "black")
        )
    export(p=p, outdir = outdir, name = name, w=w, h=h)
}