#' @TODO 构建交叉证实数据list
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
#' @param  partition1_size 分割得到的第一个set所占的样本比例
#' @param  cat_col 需要在分割的两个数据set中，保持分布一致的离散型特征
#' @param  num_col 需要在分割的两个数据set中，保持分布一致的连续型特征
#' @param  id_col 唯一ID列
#' @param  times 随机分割多少次
#' @returnType list
#' @return 交叉证实所需的数据list
#  长度为fold的list，每一个list元素也是list，包含train和validate矩阵
#'
#' @author ZGX
#
split_matrix_cv <- function(inputArr=NULL, partition1_size=0.8, cat_col="PFS_status", num_col="PFS_days", id_col="PID", times=5){
    # 两种方法
    # R package groupdata2
    # https://rdrr.io/github/LudvigOlsen/R-splitters/man/partition.html
    # R package caret
    # https://www.rdocumentation.org/packages/caret/versions/6.0-86/topics/createDataPartition
    library(groupdata2)
    res_list <- list()
    for(i in 1:times){
        res_list_tmp <- partition(data=inputArr, p=partition1_size, cat_col=cat_col, num_col=num_col, id_col=id_col)
        names(res_list_tmp) <- c("train", "validate")
        res_list[[i]] <- res_list_tmp
    }
    return(res_list)
}
