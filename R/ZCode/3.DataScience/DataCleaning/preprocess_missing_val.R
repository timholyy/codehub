#' @TODO 处理缺失值NA
#' @param input 输入数据，支持矩阵和向量
#' @param method 替换方法
#' @returnType 矩阵或向量
#' @return 替换NA之后的矩阵或向量
#'
#' @author ZGX
#
preprocess_missing_val <- function(input=NULL, sub_val=NULL, method=c("mean", "median")){
    # We have three methods to deal with missing values:
    # Exclude all of the missing observations
    # Impute with the mean
    # Impute with the median
    library(Hmisc)
    preprocess_vector <- function(input=NULL, sub_val=NULL, method="mean"){
        res <- input
        if(!is.null(sub_val)){
            sub_idx <- which(is.na(res))
            if(length(sub_idx)>0)
                res[sub_idx] <- 0
        }else{
            if(method[1]=="mean"){
                res <- impute(x=input, fun=mean)
            }
            if(method[1]=="median"){
                res <- impute(x=input, fun=median)
            }
        }
        return(res)
    }
    
    res <- input
    if(is.matrix(input) || is.data.frame(input)){
        res <- apply(input, 2, preprocess_vector, sub_val=sub_val, method=method[1])
    }else{
        res <- preprocess_vector(input=input, sub_val=sub_val, method=method[1])
    }
    return(res)
}



