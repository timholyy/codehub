#' @TODO 计算两个矩阵中特征的相关性
#' @param input1 输入矩阵，行为样本，列为特征，必须有列名
#' @param input2 输入矩阵，行为样本，列为特征，必须有列名
# 注意input1，input2必须是相同行数的，且行的顺序一致
#' @param cor_method 相关性方法
#' @returnType list
#' @return 返回list中包含相关性矩阵correlation，和显著性矩阵pvalue
#
#' @author ZGX
cor_asymmetry <- function(input1=NULL, input2=NULL, cor_method="spearman"){
  # 构建相关性矩阵
  cor_matrix <- matrix(NA, nrow=dim(input1)[2], ncol=dim(input2)[2])
  rownames(cor_matrix) <- colnames(input1)
  colnames(cor_matrix) <- colnames(input2)
  # 构建相关性显著性矩阵
  pvalue_matrix <- matrix(NA, nrow=dim(input1)[2], ncol=dim(input2)[2])
  rownames(pvalue_matrix) <- colnames(input1)
  colnames(pvalue_matrix) <- colnames(input2)
  for(i in 1:dim(input1)[2]){
    for(j in 1:dim(input2)[2]){
      cor_test_res <- cor.test(input1[,i], input2[,j], method=cor_method)
      cor_matrix[i, j] <- cor_test_res$estimate
      pvalue_matrix[i, j] <- cor_test_res$p.value
    }
  }
  return(list(correlation=cor_matrix, pvalue=pvalue_matrix))
}
