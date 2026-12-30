#' @TODO 计算AUC并输出ROC曲线
#' @param  test_label 验证集合数据标签，必须用数字表示标签
#' @param  predict_value 机器学习的预测打分
#' @param  outprefix 图片输出前缀，若为NULL，则不输出图片
#' @param  out_PR 是否输出PR曲线
# 举例，若outprefix="/path/abc"，则输出以下两个文件
# /path/abc.ROC.pdf
# /path/abc.PRROC.pdf
#' @returnType data.frame
#' @return 计算得到的AUC_ROC和AUC_PR
#
# > res_df
#   AUC_ROC    AUC_PR
# 1    0.75 0.8463095
#
#' @author ZGX
#
summary_AUC <- function(test_label=NULL, predict_value=NULL, outprefix=NULL, out_PR=TRUE){
    # 计算ROC-AUC
    library(pROC)
    library(PRROC)
    curve_ROC <- roc(test_label, predict_value)
    AUC_ROC <- auc(curve_ROC)
    # 是否输出ROC曲线的图片
    if(!is.null(outprefix)){
        pdf(paste0(outprefix, ".ROC.pdf"))
        plot(curve_ROC)
        dev.off()
    }
    res_df <- data.frame(AUC_ROC=AUC_ROC)
    # 计算AUC 95% CI
    # ci(roc1, of = "auc")

    # outTab=data.frame()
    # for(i in colnames(data[,3:ncol(data)])){
    #         myroc <- roc(data$Group,data[,i],ci = T)
    # outTab=rbind(outTab,cbind(factor=i,
    #                           AUC=myroc[["ci"]][2],
    #                           U_95CI=myroc[["ci"]][1],
    #                           L_95CI=myroc[["ci"]][3]
    #                           ))}
    # 是否输出PR结果
    if(out_PR){
        # 计算PR-AUC
        curve_PR <- pr.curve(scores.class0=predict_value, weights.class0=as.numeric(test_label), curve=TRUE, rand.compute=TRUE)
        AUC_PR <- curve_PR$auc.davis.goadrich
        # 是否输出PR曲线的图片
        if(!is.null(outprefix)){
            pdf(paste0(outprefix, ".PRROC.pdf"))
            plot(curve_PR)
            dev.off()
        }
        # 构建返回矩阵
        res_df <- data.frame(AUC_ROC=AUC_ROC, AUC_PR=AUC_PR)
    }
    return(res_df)
}
