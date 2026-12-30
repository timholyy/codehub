#' @TODO 转换数据矩阵到 EnrichedHeatmap 格式
#' @param inputArr 输入的信号矩阵
#’ DeepTools computeMatrix 函数返回的gz数据，并且必须经过getSplitArrFromDeepTools分割
#' @param extend.up, extend.down 上下游扩展的碱基数(bp)
#' @param binSize 窗口大小(bp)
#' @param signal_name, target_name 信号和目标区间的名字
#' @param
#' @returnType matrix
#' @return
#' 适用于EnrichedHeatmap的矩阵
#'
#' @author ZGX
#' NOTE: Index files and query files MUST be bgzipped
#' 参考文献：
#' 参考链接：https://github.com/jokergoo/EnrichedHeatmap/issues/9
EnrichedHeatmap.convArr2normalizeToMatrix <- function(inputArr=NULL, extend.up=1000, extend.down=1000, binSize=10, signal_name="H3K4me1", target_name="TSS"){
  # You need to add several attributes to the matrix. These attributes are:
  # load("/home/sda/ex1T/LncRNATarPattern/Results/S0.Data/test4EnrichedHeatmap/lr.matrix.numeric.sort.list.RData")
  # lr.matrix.numeric.sort.list.conv <- lapply(lr.matrix.numeric.sort.list, getSplitArr, conv2numric=FALSE, log2conv=FALSE, maxRange=c(0,10000000000))
  # inputArr=lr.matrix.numeric.sort.list.conv$"MALAT1.MCF7"[[1]]
  # extend.up=1000; extend.down=1000; binSize=10; signal_name="H3K4me1"; target_name="TSS"
  mat <- inputArr
  colnames(mat) <- c(paste0("u", 1:(extend.up/binSize)), paste0("d", 1:(extend.up/binSize)))
  # mat <- as.numeric(t(inputArr))
  # upstream_index: a vector of index of columns which correspond to upstream. In your case, it should be:
  attr(mat, "upstream_index") <- 1:(extend.up/binSize)
  # downstream_index: a vector of index of columns which correspond to the downstream. In your case, it should be:
  attr(mat, "downstream_index") <- 1:(extend.up/binSize)+extend.down/binSize
  # target_index: a vector of index of columns which correspond to target body. In your case, it should be:
  attr(mat, "target_index") = integer(0)
  # extend: a vector of length two which correspond to the extension to upstream and downstream:
  attr(mat, "extend") = c(extend.up, extend.down)
  # smooth: whether signals are removed. I think it should be FALSE here? Not important for making the heatmap
  attr(mat, "smooth") = FALSE
  # signal_name: not very important, but still you should better give it a name
  attr(mat, "signal_name") = signal_name
  #   target_name: not very important neither
  attr(mat, "target_name") = target_name
  # target_is_single_point: not very important, in your case, it should be TRUE (because target is tss)
  attr(mat, "target_is_single_point") = TRUE
  # empty_value: what is the value for those bins where there is no signal overlapped. I guess it is zero?
  attr(mat, "empty_value") = 0
  # class: add normalizedMatrix to the class attributes:
  class(mat) <- c("normalizedMatrix", "matrix")
  return(mat)
  # If everything is correctly set, when you enter mat, something like following will show:
    # > mat
    # Normalize something to something:
    # Upstream 2500 bp (125 windows)
    # Downstream 2500 bp (125 windows)
    # Not include target regions
    # 16380 signal regions
  # Then you can use it for EnrichedHeatmap() to make the heatmap.
  # library(EnrichedHeatmap)
  # EnrichedHeatmap(mat)
  #
  # 注意，在最新版的EnrichedHeatmap包中提供了as.normalizedMatrix函数，该函数很方便地转换
  # mat2 = as.normalizedMatrix(mat, k_upstream = 100, k_downstream = 100, extend = 1000, signal_name= "H3K4me1 RPKM", target_name="H3K4me1")
  # EnrichedHeatmap(mat2)
}
