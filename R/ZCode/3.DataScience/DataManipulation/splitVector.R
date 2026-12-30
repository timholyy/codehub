#' @TODO 将数值型向量分割成近似或相等长度的list
#' @param  inputs  输入数据，数值型向量
#' @param  breaks  基于哪些值分割，length=11则返回十份
#' @returnType  list
#' @return  返回分割后的数值型向量 list
#'
#' @author  ZGX
splitVector <- function(inputs=NULL, breaks=seq(0, 1, length=11)){
  segmentVals <- quantile(inputs, probs=breaks)
  splitResList <- split(inputs, findInterval(inputs, segmentVals, rightmost.closed=TRUE))
  return(splitResList)
}
