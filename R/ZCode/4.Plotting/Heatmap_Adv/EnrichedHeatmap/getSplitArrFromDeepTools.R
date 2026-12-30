#' @TODO 分割 DeepTools 矩阵到 complexHeatmap 格式
#' @param inputArr DeepTools 返回的LR.gz矩阵
#' @param conv2numric 是否转换为向量，不要转换
#' @param log2conv 是否log2(x+1)转换
#' @param maxRange 是否设置最大值区间，设置这个的时候最好log2conv=FALSE
#' @param selectCols 提取矩阵特定列进行转换，因为DeepTools 返回的gz矩阵的前六列是基因组区间信息，并非信号，因此去除
#' @returnType 返回 list
#' @return 每个元素为一个信号的矩阵（splitLen=200列）
#
#' @author ZGX
getSplitArrFromDeepTools <- function(inputArr, splitLen=200, conv2numric=FALSE, log2conv=TRUE, maxRange=c(0,50), selectCols=7:dim(inputArr)[2]){
  inputArr <- inputArr[,selectCols]
  if(log2conv){
    inputArr <- apply(inputArr, 2, function(x){
      lessIdx <- which(x<0)
      if(length(lessIdx)>0)
        x[lessIdx] <- 0
      return(x)
    })
    inputArr <- log2(inputArr+1)
  }
  col.idx <- 1:dim(inputArr)[2]
  col.idx.list <- split(col.idx, ceiling(col.idx/splitLen))
  inputArrList <- list()
  for(i in 1:length(col.idx.list)){
    inputArrList[[i]] <- inputArr[,col.idx.list[[i]]]
  }
  if(!is.null(maxRange)){
    inputArrList <- lapply(inputArrList, function(z){
      apply(z, 2,function(y){
        idx_min <- which(y<maxRange[1])
        idx_max <- which(y>maxRange[2])
        if(length(idx_min)>0)
          y[idx_min] <- maxRange[1]
        if(length(idx_max)>0)
          y[idx_max] <- maxRange[2]
        return(y)
      })
    })
  }
  # if(conv2numric){
  #   inputArrList <- lapply(inputArrList, function(x){
  #     as.numeric(t(x))
  #   })
  # }
  return(inputArrList)
}
