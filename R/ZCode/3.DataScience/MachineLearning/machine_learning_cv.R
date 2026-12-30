#' @TODO 构建机器学习模型并进行交叉证实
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
#' @param  variable_cols 自变量索引，可用数字或列名
#' @param  response_col 因变量索引，可用数字或列名
#' @param  fold k-fold cross validation
#' @param  method 机器学习方法
#' @param  out_dir 输出AUC图片的目录，若为NULL则不输出，注意需要有最后面的目录斜线"/"，例如"/my_path/out_dir/"
#' @returnType
#' @return 训练的机器学习模型对象
#'
#' @author ZGX
#
machine_learning_cv <- function(inputArr=NULL, variable_cols=NULL, response_col=NULL, id_col="PID", partition1_size=0.8, fold=5, 
    method=c("randomForest"), eval_metric = "merror", objective = "multi:softmax", out_dir=NULL, out_PR=FALSE){
    # 构建交叉证实数据list 
    data_cv_list <- split_matrix_cv(inputArr=inputArr, partition1_size=partition1_size, cat_col=response_col, num_col=NULL, id_col=id_col, times=fold)
    # 显示数据分割情况
    print(lapply(data_cv_list, function(x){
        (sapply(x, dim))
    }))
    # split_matrix_cv(inputArr=inputArr, fold=5)
    # 构建返回模型对象list
    model_obj_list <- list()
    # 构建AUC list
    res_df_list <- list()
    for(i in 1:length(data_cv_list)){
        train_data <- as.data.frame(data_cv_list[[i]]$train, check.names=FALSE)
        validate_data <- as.data.frame(data_cv_list[[i]]$validate, check.names=FALSE)
        # if(method[1]=="randomForest"){
            # library(randomForest) 
        # 构建机器学习模型
        model_obj <- machine_learning(inputArr=train_data, variable_cols=variable_cols, response_col=response_col, method=method, eval_metric = eval_metric, objective = objective)
        # 对验证集进行预测
        res_pred <- predict(model_obj, as.matrix(validate_data[, variable_cols]), type="prob")
        # 提取验证集样本标签
        test_label <- as.character(validate_data[, response_col])
        # 计算AUC
        outprefix <- NULL
        # 是否输出AUC图片
        if(!is.null(out_dir)){
            outprefix <- paste0(out_dir, "model_", i)
            checkDir(dirname(outprefix))
        }
        if(method=="randomForest"){
            res_df <- summary_AUC(test_label=test_label, predict_value=res_pred[, 2], outprefix=outprefix, out_PR=out_PR)
        }
        if(method=="xgboost"){
            res_df <- summary_AUC(test_label=test_label, predict_value=res_pred, outprefix=outprefix, out_PR=out_PR)
        }   
        res_df <- data.frame(Model=paste0("model_", i), res_df)
        # 构建返回值
        model_obj_list[[i]] <- model_obj
        res_df_list[[i]] <- res_df
        # }
    }
    # 合并AUC list为矩阵
    res_AUC_df <- Reduce("rbind", res_df_list)
    # 构建返回list
    return(list(model_obj_list=model_obj_list, res_AUC_df=res_AUC_df))
}