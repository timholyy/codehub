# 输入是一个data.frame需要有Time、Status、Score三列
draw_KM <- function(
    frame,
    group=NULL,
    time=NULL,
    status=NULL,
    level = c("High","Low"),
    name = NULL,
    xlab = "OS(Years)",
    ylab = "Survival probability",
    best_cut_minprop = NULL,
    palette = "npj",
    legend_title = NULL,
    suffix = "",
    break_by=3,
    xlim=NULL,
    ylim=101,
    outdir = base::getwd(),
    w=7,
    h=6,
    show=FALSE
    ) 
{
    suppressPackageStartupMessages(library(survival))
    suppressPackageStartupMessages(library(survminer))

    frame$Time <- base::as.numeric(frame$Time) / 365
    frame$Status %<>% base::as.integer()

    if(is.null(xlim)) xlim <- base::max(frame$Time)
    if(is.null(group)){
        frame$Score %<>% base::as.numeric()
        # 分组
        if (is.null(best_cut_minprop)) {
            cut <- stats::median(frame$Score)
        } else {
            sur.cut <- survminer::surv_cutpoint(data = frame, time = "Time", event = "Status", variables = "Score", minprop = best_cut_minprop)
            cut <- summary(sur.cut)$cutpoint 
        }
        groups <- ifelse(frame$Score > cut,level[1], level[2])
    }else {
        groups <- dplyr::pull(frame,group)
    }

    
    data.table::data.table(Sample = frame$Sample, Group = groups) %>%
        data.table::fwrite(base::file.path(outdir,str_glue("Table{name}_group.csv")))
    frame$Group <- base::factor(groups,levels=level)
    # if(name!='Score'){colnames(frame)[colnames(frame)=="Score"] <- name}
    # Formula <- paste0("Surv(Time, Status) ~ ", name)
    
    data_fit <- survival::survfit(survival::Surv(Time, Status) ~ Group, data = frame)
    data_survdiff <- survival::survdiff(survival::Surv(Time, Status) ~ Group, data = frame)
    pvalue <- data_survdiff$pvalue
    HR <- (data_survdiff$obs[2]/data_survdiff$exp[2])/(data_survdiff$obs[1]/data_survdiff$exp[1])
    HR <- 1/HR
    lower95 <- exp(log(HR) - qnorm(0.975) * sqrt(1 / data_survdiff$exp[2] + 1 / data_survdiff$exp[1]))
    upper95 <- exp(log(HR) + qnorm(0.975) * sqrt(1 / data_survdiff$exp[2] + 1 / data_survdiff$exp[1]))

    if (pvalue < 0.001) {
        pval <- paste0("p < 0.001", "\n", "HR = ", round(HR, 2), "\n", "95%CI (", round(lower95, 2), "-", round(upper95, 2), ")")
    } else {
        pval <- paste0("p = ", round(pvalue, 4), "\n", "HR = ", round(HR, 2), "\n", "95%CI (", round(lower95, 2), "-", round(upper95, 2), ")")
    }

    res <- survminer::ggsurvplot(
        data_fit,
        data = frame,
        conf.int = FALSE,
        conf.int.style = "step",
        palette = palette,
        legend = "top",
        legend.title = legend_title,
        risk.table = "absolute", #TRUE
        # palette = palette,
        risk.table.y.text = FALSE,
        ncensor.plot = FALSE,
        xlab = xlab,
        ylab = ylab,
        xlim = c(0, xlim),
        ylim = c(0, ylim),
        size = 1.5,
        break.time.by = break_by,
        risk.table.height = 0.4,
        risk.table.fontsize = 6,
        risk.table.col = legend_title,
        tables.y.text = F,
        font.x = 20,
        font.y = 20,
        font.xtickslab = 18,
        font.ytickslab = 18,
        fun = function(y) y * 100,
        axes.offset = F
    )

    res$plot <- res$plot + annotate("text",
        x = 0.12, y = 40,
        ymin = 0.12 ,
        label = pval,
        size = 5,
        hjust = 0,
        vjust = 1
    )

    p1 <- ggpubr::ggarrange(res$plot, res$table, ncol = 1, align = "v", heights = c(0.6, 0.4))
    export(p = p1, outdir=outdir, name = name, w = w, h = h)
    
    if(show){
        return(p1)
    }else {
        return(pvalue)
    }
}
