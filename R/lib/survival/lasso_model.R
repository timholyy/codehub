#' @TODO lasso-cox构建预后模型
#' @title ### lasso-cox构建预后模型
#' @description 需要外部定义一个pic空list，用于存放基础绘图
#' @param signaturelist 输入的signature向量
#' @param outdir 结果输出路径
#' @param exp 包含signature的矩阵，signature在行样本在列
#' @param clin 样本临床信息，包含sample列并且sample列与exp列名是一致的
#' @param signaturetype 类型，用于输出文件的命名
#' @param seed 设置随机的种子，默认123456
#' @param timecol 生存时间对应的列名
#' @param statuscol 生存状态对应的列名
#' @param color_fun 热图中coef的颜色
#' >color_fun1
#' "#377EB8" "#E41A1C" "#4DAF4A" "#FF7F00" "#984EA3" "#F781BF" "#A65628"
#' @return *data.frame*
#' @examples lasso_res <- lasso_model(signaturelist = cox_res$cox_signature, outdir = out_dir, exp = data_exp, clin = data_clin_surv, signaturetype = "X", timecol = "OS.time", statuscol = "OS", color_fun = color_fun1)
#' @author *CY*
#'
lasso_model <- function(signaturelist = NULL, outdir = NULL, exp = NULL, clin = NULL, signaturetype = NULL, seed = 123456, timecol = "time", statuscol = "status", color_fun = color_fun1) {
    if (!dir.exists(outdir)) {
        dir.create(outdir)
    }
    message(sprintf("input signature name is %s", length(signaturelist)))
    message(sprintf("exist signature name is %s", sum(rownames(exp) %in% signaturelist)))
    suppressPackageStartupMessages(library(glmnet))
    # 过滤生存信息不全的样本
    colnames(clin)[colnames(clin) == timecol] <- "time"
    colnames(clin)[colnames(clin) == statuscol] <- "status"
    clin <- clin %>%
        dplyr::mutate(time = as.numeric(time), status = as.numeric(status)) %>%
        dplyr::filter(time > 0 & status != "" & status != "NA")
    # 整合
    infor <- exp %>%
        .[(rownames(exp) %in% signaturelist), ] %>%
        t() %>%
        as.data.frame() %>%
        rownames_to_column(., "Sample") %>%
        merge(., clin, by = "Sample")
    x <- as.matrix(infor[, signaturelist])
    rownames(x) <- infor$Sample
    y <- data.matrix(Surv(infor$time, infor$status))
    set.seed(seed)
    fit <- glmnet::glmnet(x, y, family = "cox")
    picture[[1]] <<- fit
    cv.fit <- cv.glmnet(x, y, family = "cox")
    picture[[2]] <<- cv.fit
    Coefficients <- coef(fit, s = cv.fit$lambda.min)
    # Active.Index <- Coefficients %>% as.matrix() %>% as.data.frame() %>% rename('1'='coef') %>% mutate(coef=as.numeric(coef)) %>% pull(coef) != 0
    Active.Index <- which(Coefficients != 0)
    Active.Coefficients <- Coefficients[Active.Index]
    lasso_signature <- row.names(Coefficients)[Active.Index]
    message(sprintf("after lasso signature name is %s", length(lasso_signature)))
    signature_coef <- data.frame(signature = lasso_signature, coef = Active.Coefficients)
    signature_coef$signature <- as.character(signature_coef$signature)
    write.table(signature_coef, file = paste0(outdir, "/SupplementaryTable_", signaturetype, "_lasso_Coefficients.txt"), quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)
    # 系数bar图
    signature_coef[, "group"] <- ifelse(signature_coef$coef > 0, "pos", "neg")
    coef_bar <- ggplot(
        data = signature_coef,
        mapping = aes(x = coef, y = factor(reorder(signature, coef)), fill = factor(group))
    ) +
        geom_bar(stat = "identity", color = "black", width = .8, size = .6) +
        theme_pubr() +
        guides(fill = "none") +
        ylab("") +
        xlab("Coefficient") +
        scale_fill_manual(values = color_fun)
    # 合图
    p <- cowplot::plot_grid(~ plot(picture[[1]], xvar = "lambda"), ~ plot(picture[[2]]), coef_bar, labels = "AUTO", ncol = 3, label_size = 24, scale = c(1, 1, 0.9))
    export(p = p, h = 6, w = 18, outdir = outdir, name = paste0("_", signaturetype, "_lasso"))

    return(signature_coef)
}
picture <- list()
