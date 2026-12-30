#' @TODO 矩阵类型转换，将矩阵在long和wide之间进行转换 (dataframe2ggplot, 由此函数升级而来)
#' @param inputArr 输入矩阵
#' @param wide2long 是否是从wide到long的转换
#  keyCols和valueCols两个参数需要根据wide2long取值不同有不同的作用
#' @param keyCols
# 哪些列在进行转换之后不动 (wide2long=TRUE)
# 哪一列代表分组信息，转换后，将作为wide矩阵的列；换句话说，希望哪一列中的值变为转换后的列名 (wide2long=FALSE)
#' @param valueCols
# 哪些列是数据列，在转换之后会归为一列 (wide2long=TRUE)
# 哪一列是数据列，在转换之后会作为对应的值填充到输出的wide矩阵中 (wide2long=FALSE)
#' @returnType data.frame
#' @return 返回long/wide转换后的矩阵
#'
#' @author ZGX
convArrType <- function(inputArr=NULL, keyCols=NULL, valueCols=NULL, wide2long=TRUE){
  # There are two sets of methods that are explained below:
  # gather() and spread() from the tidyr package. This is a newer interface to the reshape2 package.
  # melt() and dcast() from the reshape2 package.
  # If you need to use tidyr::gather() programmatically, you may need to use variables containing column names. To do this, you should use the tidyr::gather_() function instead, which takes strings instead of bare (unquoted) column names.
  if(wide2long){
    library(reshape2)
    convArr <- melt(inputArr, id.vars=keyCols, measure.vars=valueCols, na.rm=FALSE, value.name="value")
    # > head(olddata_wide)
    # >   subject sex control cond1 cond2
    # > 1       1   M     7.9  12.3  10.7
    # > 2       2   F     6.3  10.6  11.1
    # > 3       3   F     9.5  13.1  13.8
    # > 4       4   M    11.5  13.4  12.9
    # Specify id.vars: the variables to keep but not split apart on
    # melt(olddata_wide, id.vars=c("subject", "sex"))
    #>    subject sex variable value
    #> 1        1   M  control   7.9
    #> 2        2   F  control   6.3
    #> 3        3   F  control   9.5
  }else{
    #convArr <- dcast(inputArr, subject + sex ~ condition, value.var="measurement")
    library(tidyr)
    #inputArr2 <- data.frame(inputArr, add4conv_id=1:dim(inputArr)[1])
    convArr <- spread(data=inputArr, key=keyCols, value=valueCols)
  }
  #colnames(convArr) <- c("Key", "Type", "Value")
  return(convArr)
}
