#' @TODO 单因素cox分析加km生存曲线绘制
#' @title ### 单因素cox分析加km生存曲线绘制
#' @description 单因素cox分析筛选预后相关的signature，并绘制signature的高低分组生存曲线
#' @param signaturelist 输入的signature向量
#' \>signaturelist
#' "MCM4"     "FEN1"     "MCM2"     "MCM6"     "RFC4"     "POLE2"    "RNASEH2A"
#' @param exp 包含signature的矩阵，signature在行样本在列
#' @param clin 样本临床信息，包含sample列并且sample列与exp列名是一致的
#' @param coxp 单因素cox与预后相关的阈值P，默认0.05
#' @param bygroup 是否分组进行单因素cox，默认TRUE
#' @param timecol 生存时间对应的列名
#' @param statuscol 生存状态对应的列名
#' @param color_fun 样本高低分组的颜色
#' \>color_fun
#' "#377EB8" "#E41A1C" "#4DAF4A" "#FF7F00" "#984EA3" "#F781BF" "#A65628"
#' @param xlab 字符串，x轴坐标名
#' @param savekmplot 逻辑向量，默认为TRUE
#' @param best_cut 是否最优分组，默认FALSE
#' @param minprop 切割样本分布比例，默认0.1
#' @return *list*, 包含四个元素：
#' - `coxResult` 输入的signature（在exp中存在）的单因素结果
#' - `cox_signature` 根据coxp筛选的与预后相关的特征
#' - `sigcoxResult` 预后相关的特征的单因素结果
#' - `kmplot` 预后相关的特征的生存曲线list
#' @examples cox_res <- signature_cox(signaturelist = signature, exp = data_exp, clin = data_clin_surv, coxp = 0.05, bygroup = TRUE, timecol = "OS.time", statuscol = "OS", color_fun = color_fun1)
#' @author *CY*
#'
signature_cox <- function(signaturelist = NULL, exp = NULL, clin = NULL, coxp = 0.05, bygroup = TRUE,
                          timecol = "time", statuscol = "status", color_fun = color_fun1, xlab = "days", savekmplot = TRUE,
                          best_cut = FALSE, minprop = 0.1) {
    library(survival)
    library(survminer)
    uselist <- base::intersect(rownames(exp), signaturelist)
    message(paste0("num of signature used for cox is ", length(uselist)))
    # 过滤生存信息不全的样本
    colnames(clin)[colnames(clin) == timecol] <- "time"
    colnames(clin)[colnames(clin) == statuscol] <- "status"
    clin <- clin %>%
        dplyr::mutate(time = as.numeric(time), status = as.numeric(status)) %>%
        dplyr::filter(time > 0 & status != "" & status != "NA")
    # 表达谱和生存信息取交集
    infor <- exp[uselist, ] %>%
        t() %>%
        as.data.frame() %>%
        rownames_to_column(., "Sample") %>%
        merge(., clin %>% dplyr::select(Sample, time, status), by = "Sample")
    # 单因素cox分析
    coxResult <- sapply(uselist, function(x) {
        # x = 'IDO1'
        dat <- cbind.data.frame(time = infor$time, status = infor$status, Value = infor[, x])
        if (bygroup) {
            # cut <- median(dat[,3])
            if (best_cut) {
                sur.cut <- surv_cutpoint(data = dat, time = "time", event = "status", variables = "Value", minprop = minprop)
                cut <- summary(sur.cut)$cutpoint
            } else {
                cut <- median(dat[, 3])
            }
            dat[, 3] <- factor(ifelse(dat[, 3] > cut, "High", "Low"), levels = c("Low", "High"))
        }
        cox <- as.formula("Surv(time,status) ~ Value") %>% coxph(data = dat)
        pvalue <- summary(cox)$wald["pvalue"]
        HR <- summary(cox)$coef[, 2]
        lower95 <- summary(cox)$conf.int[, "lower .95"]
        upper95 <- summary(cox)$conf.int[, "upper .95"]
        res <- c(round(pvalue, 5), round(HR, 5), round(lower95, 5), round(upper95, 5))
        return(res)
    }) %>%
        t() %>%
        as.data.frame()
    colnames(coxResult) <- c("pvalue", "HR", "Low 95%CI", "High 95%CI")
    sigcoxResult <- coxResult %>%
        dplyr::arrange(`pvalue`) %>%
        dplyr::filter(`pvalue` < coxp)
    # sigcoxResult <- coxResult[which(coxResult[, 1] < coxp), ] %>% dplyr::arrange(`pvalue`)
    cox_signature <- rownames(sigcoxResult)
    message(c("cox signature num is ", length(cox_signature)))

    # km生存曲线
    if (savekmplot) {
        kmplot <- lapply(cox_signature, function(x) {
            dat <- cbind.data.frame(time = infor$time, status = infor$status, Group = infor[, x])
            if (best_cut) {
                sur.cut <- surv_cutpoint(data = dat, time = "time", event = "status", variables = "Group", minprop = minprop)
                cut <- summary(sur.cut)$cutpoint
            } else {
                cut <- median(dat[, 3])
            }
            dat[, 3] <- factor(ifelse(dat[, 3] > cut, "High", "Low"), levels = c("Low", "High"))
            # dat[, 3] <- factor(ifelse(dat[, 3] > median(dat[, 3]), "High", "Low"), levels = c("Low", "High"))
            data_plot <- survfit(Surv(time, status) ~ Group, data = dat)
            data_survdiff <- survdiff(Surv(time, status) ~ Group, data = dat)
            pvalue <- 1 - pchisq(data_survdiff$chisq, length(data_survdiff$n) - 1)
            HR <- (data_survdiff$obs[2] / data_survdiff$exp[2]) / (data_survdiff$obs[1] / data_survdiff$exp[1])
            lower95 <- exp(log(HR) - qnorm(0.975) * sqrt(1 / data_survdiff$exp[1] + 1 / data_survdiff$exp[2]))
            upper95 <- exp(log(HR) + qnorm(0.975) * sqrt(1 / data_survdiff$exp[1] + 1 / data_survdiff$exp[2]))
            # 生存曲线中的标签
            if (pvalue < 0.001) {
                pval <- paste0("p < 0.001", "\n", "HR = ", round(HR, 2), "\n", "95%CI (", round(lower95, 2), "-", round(upper95, 2), ")")
            } else {
                pval <- paste0("p = ", round(pvalue, 4), "\n", "HR = ", round(HR, 2), "\n", "95%CI (", round(lower95, 2), "-", round(upper95, 2), ")")
            }
            ggsurvplot(data_plot,
                data = dat, conf.int = FALSE, pval = pval, conf.int.style = "step", legend = "top", legend.title = x,
                risk.table = "absolute", palette = color_fun1, pval.size = 5,
                tables.theme = theme_cleantable(), #新增参数，去掉就变回原来的样式了
                risk.table.y.text = FALSE, ncensor.plot = FALSE, xlab = xlab
            ) + ggplot2::guides(color = guide_legend(nrow = 2))
        })
        names(kmplot) <- cox_signature
    } else {
        kmplot <- NULL
    }

    return(list(coxResult = coxResult, cox_signature = cox_signature, sigcoxResult = sigcoxResult, kmplot = kmplot))
}
