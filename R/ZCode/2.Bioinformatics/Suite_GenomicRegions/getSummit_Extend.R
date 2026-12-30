#' @TODO 获取区间的中点 (summit)
#' @param regions 输入区间集合
#' @param extend 是否基于中点，上下游扩展相同大小，以获得新的区间集合
#' @param extend_size 上下游扩展大小
#' @returnType data.frame
#' @return 
#' extend=FALSE, 两列, chr, summit
#' extend=TRUE, 四列, chr, start, end, summit
#' @author ZGX
## 
# regions, 输入的区间
# 要求必须有列名，且为chr, start, end
getSummit_Extend <- function(regions=NULL, extend=FALSE, extend_size=200){
  # 构建获取区间中点的函数
  getSummit <- function(regions){
    summits <- ceiling((regions[,2]+regions[,3])/2)+1
    reArr <- data.frame(as.character(regions[,1]), summits)
    colnames(reArr) <- c("chr", "summit")
    return(reArr)
  }
  # 获取区间中点
  summits <- getSummit(regions)
  # 是否扩展
  if(extend){
    # 基于区间中点，上下游扩展相同长度
    exStart <- summits$summit-extend_size
    exEnd <- summits$summit+extend_size
    summitExRegions <- data.frame(summits, exEnd, summits[,"summit"])
    summitExRegions[,2] <- exStart
    colnames(summitExRegions) <- c("chr", "start", "end", "summit")
    return(summitExRegions)
  }else{
    return(summits)
  }
}
