#' @TODO 转换不同长度的list为矩阵
#' @param  input_list  输入list
#
# 输入的list是一种双层list，形如下：
# > head(input_list)
# $`100004_QYXI_CF`
# $`100004_QYXI_CF`$ATRX
# [1] 0.00508044
#
# $`100004_QYXI_CF`$DNMT3A
# [1] 0.007017544
#
# $`100004_QYXI_CF`$GRIN2A
# [1] 0.004953765
#
# 或者list里面是data.frame也成
#
#' @returnType  data.frame
#' @return  返回矩阵，没有值的用NA填充
#'
#' @author  ZGX
#
merge2df <- function(input_list=NULL){
  library(plyr)
  df <- ldply(input_list, data.frame)
  return(df)
}
