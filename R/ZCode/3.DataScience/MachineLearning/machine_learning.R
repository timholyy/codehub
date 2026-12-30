#' @TODO 构建机器学习模型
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
#' @param  method 机器学习方法
#' @returnType
#' @return 训练的机器学习模型对象
#'
#' @author ZGX
#
machine_learning <- function(inputArr=NULL, variable_cols=NULL, response_col=NULL, method=c("randomForest", "xgboost"), seed_num=1234, eval_metric = "merror", objective = "multi:softmax"){
    machine_learning_obj <- NA
    # 训练数据提取，提取因变量factor
    response_variable <- as.factor(as.character(inputArr[, response_col]))
    # 训练数据提取，提取自变量矩阵
    train_arr <- inputArr[, variable_cols]
    # 随机森林
    if(method[1]=="randomForest"){
        library(randomForest)
        machine_learning_obj <- randomForest(y=response_variable, x=train_arr)
    }
    if(method[1]=="xgboost"){
        library(xgboost)
        set.seed(seed_num)
        machine_learning_obj <- xgboost(data = as.matrix(inputArr[, variable_cols]), label = inputArr[, response_col], 
            eta = 0.3, max_depth = 15, nround=25, subsample = 0.5, colsample_bytree = 0.5,
            eval_metric = eval_metric, objective = objective, nthread = 24)
    }
    return(machine_learning_obj)
}
