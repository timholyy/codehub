#' @TODO 数值型矩阵标准化
#' @param inputArr 输入矩阵
#' @param method 标准化方法
#' @param pseudocount 标准化之前，添加的假值，只用于log标准化
#' @param annoCols 哪些列是注释列，输入数值型向量
#' @returnType data.frame
#' @return 返回标准化后的矩阵
#'
#' @author ZGX
#
normalize <- function(inputArr=NULL, method=c("zscore", "log2"), pseudocount=1, annoCols=NULL){
  inputArr_norm <- NA
  inputArr_num <- inputArr
  # 是否有注释列
  if(!is.null(annoCols)){
    # 提取数值型部分
    inputArr_num <- inputArr[, setdiff(1:dim(inputArr)[2], annoCols)]
  }
  if(method[1]=="zscore"){
    # 注意，如果数据全是相同的值，则zscore时候会产生NaN，例如全是0
    # 因此需要删除这些列
    exIdx <- which(apply(inputArr_num, 2, function(x){
      length(unique(x))>1
    }))
    # zscore标准化
    inputArr_norm <- scale(inputArr_num[, exIdx])
  }
  if(method[1]=="log2"){
    inputArr_norm <- log2(inputArr_num+pseudocount)
  }
  # 是否有注释列
  if(!is.null(annoCols)){
    # 输出矩阵，拼接注释列
    inputArr_norm <- data.frame(inputArr[, annoCols], inputArr_norm)
  }
  return(inputArr_norm)
}