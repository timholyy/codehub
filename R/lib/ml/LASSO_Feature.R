#--------------lasso model-------------------
LASSO_Feature <- function(X,y,output_dir,nfolds=10,seed=0,weights=NULL) {
    library(glmnet)
    set.seed(seed)
    fit1 <- cv.glmnet(X, y, family = "binomial", type.measure = "deviance",weights=weights,nfolds=nfolds)

    # 绘制图片1
    pdf(file = paste0(output_dir, "lasso_res_1.pdf"), width = 4, height = 4)
    plot(fit1)
    dev.off()
    # 查看模型各变量系数
    fit1_coef_lambda.min <- coef(fit1, s = fit1$lambda.min)
    # 查看系数非0变量
    fit1.min <- fit1_coef_lambda.min[which(fit1_coef_lambda.min != 0), ]
    # 矩阵转换，使上面结果更方便查看
    fit1.min_2 <- matrix(fit1.min, length(fit1.min), 1)
    rownames(fit1.min_2) <- names(fit1.min)
    colnames(fit1.min_2) <- c("coef")
    lasso_res <- fit1.min_2 %>%
        as.data.frame() %>%
        rownames_to_column("gene")
    lasso_res <- lasso_res[-1, ]
    # 输出结果
    write.table(lasso_res, paste0(output_dir, "/lasso_res.txt"), row.names = F, quote = F, sep = "\t")
    fit2 <- glmnet(X, y, family = "binomial",weights=weights,alpha=1)
    pdf(file = paste0(output_dir, "/lasso_res_2.pdf"), width = 4, height = 4)
    plot(fit2)
    dev.off()
    lasso_feature <- pull(lasso_res, gene)
    fwrite(data.table(lasso_feature = lasso_feature), paste0(output_dir, "lasso_feature.csv"))

    return(lasso_feature)
}
