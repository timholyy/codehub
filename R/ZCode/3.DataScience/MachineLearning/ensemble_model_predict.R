#' @TODO 利用ensemble model进行预测，并评估AUC
#' @param  inputArr 输入矩阵
# > head(inputArr)
#      GSM_ID KEGG_Platinum_drug_resistance KEGG_Antifolate_resistance
# 1 GSM710497                    0.05206801                 -0.3804703
# 2 GSM710508                   -0.82375920                 -0.1153586
# 3 GSM710509                    0.25500564                  0.4276357
# 4 GSM710510                    0.81717771                  0.2880838
# 5 GSM710511                   -0.71477130                  0.2220685
# 6 GSM710512                    0.01810739                 -0.6034500
#   KEGG_Endocrine_resistance KEGG_ABC_transporters KEGG_Chemical_carcinogenesis
# 1                 0.6117179             0.9361991                    1.0442983
# 2                -1.0611482             0.6120437                    0.2665132
# 3                 0.1413002            -0.8231601                   -0.8811850
# 4                -0.1011530             0.4123976                   -0.8599918
# 5                -0.6872981             0.1616895                   -0.9843267
# 6                -1.1151547            -2.1819522                   -1.2306150
#   ABC_Transporters Cancer_Stemness Grade_Miller_Payne
# 1        0.4656412       1.1463989            Grade45
# 2       -0.2414655      -0.6451059            Grade45
# 3       -0.9546433      -2.0749200            Grade45
# 4        1.1510637      -0.6276642            Grade45
# 5       -1.0861093      -1.9975136            Grade45
# 6       -1.3909121       0.1651206            Grade45
#' @param  model_obj_list 基于上述矩阵的模型构建结果，可使用machine_learning_cv.R返回的结果
#' @param  variable_cols 自变量索引，可用数字或列名
#' @param  response_col 因变量索引，可用数字或列名
#' @param  outprefix AUC plot输出路径前缀
#' @returnType list
#' @return 机器学习模型预测的score和AUC
#'
#' @author ZGX
#
ensemble_model_predict <- function(inputArr=NULL, model_obj_list=NULL, variable_cols=NULL, response_col=NULL, outprefix="./test"){
    library(randomForest)
    # 提取验证集样本标签
    test_label <- as.character(inputArr[, response_col])
    # 构建AUC list
    res_df_list <- list()
    for(i in 1:length(model_obj_list)){
        # 对验证集进行预测
        res_pred <- predict(model_obj_list[[i]], inputArr[, variable_cols], type="prob")
        res_df_list[[i]] <- res_pred[, "1"]
    }
    res_df <- as.data.frame(res_df_list)
    res_score <- rowMeans(res_df)
    # 计算AUC
    checkDir(dirname(outprefix))
    res_AUC_df <- summary_AUC(test_label=test_label, predict_value=res_score, outprefix=outprefix)
    # 合并AUC list为矩阵
    res <- data.frame(test_label=test_label, predict_value=res_score)
    # res_AUC_df <- Reduce("rbind", res_df_list)
    # 构建返回list
    return(list(res=res, res_AUC_df=res_AUC_df))
}