#' @TODO 单因素cox分析
#' @title ### 单因素cox分析
#' @param input 输入数据矩阵，包含生存数据以及特征列
#' @param od 结果输出路径
#' @param feat_col 字符串向量，特征列
#' @param time_col 生存时间对应的列名
#' @param status_col 生存状态对应的列名
#' @return *list*, 包含2个元素：
#' - `cox_model_list` 输入的特征的单因素模型结果
#' - `cox_stat_res` 输入的特征的单因素统计
#' @examples
#' @author *CY*
#'
univ_cox_regression <- function(input = NULL, od = getwd(), feat_col = NULL, time_col = "time", status_col = "status") {
    check_dir(od)
    pacman::p_load(tidyverse, survival)
    intersect_feat <- Reduce(intersect, list(feat_col, colnames(input)))
    if (length(intersect_feat) > 0) {
        input %<>% dplyr::select(any_of(c(intersect_feat, time_col, status_col))) %>%
            dplyr::rename(time = all_of(time_col), status = all_of(status_col)) %>%
            filter(time > 0 & status != "" & status != "NA") %>%
            as.data.frame()
        # 构建cox model
        cox_model_list <- sapply(intersect_feat, function(x) {
            cox_model <- as.formula(paste0("Surv(time, status) ~", x)) %>% coxph(data = input)
            return(cox_model)
        })
        # 模型统计信息
        cox_stat_res <- map_dfr(intersect_feat, function(x) {
            cox_model <- cox_model_list[[x]]
            wald_pvalue <- summary(cox_model)$waldtest["pvalue"]
            Likelihood_pvalue <- summary(cox_model)$logtest["pvalue"]
            logrank_pvalue <- summary(cox_model)$sctest["pvalue"]
            pvalue <- summary(cox_model)$coefficients[, "Pr(>|z|)"] # 等特征值只有两个分组或者连续值时，默认为wald test
            HR <- summary(cox_model)$coef[, "exp(coef)"]
            lower95 <- summary(cox_model)$conf.int[, "lower .95"]
            upper95 <- summary(cox_model)$conf.int[, "upper .95"]
            coef <- summary(cox_model)$coef[, "coef"]
            Cindex <- summary(cox_model)$concordance["C"]
            Cindex_lower <- summary(cox_model)$concordance["C"] - 1.96 * summary(cox_model)$concordance["se(C)"]
            Cindex_upper <- summary(cox_model)$concordance["C"] + 1.96 * summary(cox_model)$concordance["se(C)"]
            cox_res <- data.frame(
                variable = x,
                sub_variable = rownames(summary(cox_model)$coef),
                pvalue = round(pvalue, 5),
                HR = round(HR, 5),
                lower95 = round(lower95, 5),
                upper95 = round(upper95, 5),
                coef = round(coef, 5),
                wald_pvalue = round(wald_pvalue, 5),
                Likelihood_pvalue = round(Likelihood_pvalue, 5),
                logrank_pvalue = round(logrank_pvalue, 5),
                Cindex = round(Cindex, 5),
                Cindex_lower = round(Cindex_lower, 5),
                Cindex_upper = round(Cindex_upper, 5)
            )
            rownames(cox_res) <- NULL
            return(cox_res)
        })
        write.table(cox_stat_res, file = str_glue("{od}/SupplementaryTable_univ_cox_res.txt"), quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)
        return(list(cox_model_list = cox_model_list, cox_stat_res = cox_stat_res))
    } else {
        message("特征列不存在")
        return()
    }
}
# source("/Pub/Users/cuiye/RCodes/SimbaCode/FileManipulate/check_dir.R")
