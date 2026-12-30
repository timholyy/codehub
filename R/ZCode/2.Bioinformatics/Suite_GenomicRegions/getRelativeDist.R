#' @TODO 计算一个集合内的区间相对距离（可能有问题，使用的时候需要再查一下有没有好用的package）
#' @param 
#' @param 
#' @param 
#' @returnType
#' @return
#'
#' @author ZGX
# 注意，如果peaks有重叠的话，距离会是负值，因此，本函数将负值重新赋为零
# 要求输入的 peaks必须排序
# 排序可使用 bedtools sort -i peaks.file > peaks.sort
getRelativeDist <- function(peaks, unit=c("kb", "bp")){
    # 染色体号
    chrGroup <- unique(peaks[,1])
    # 初始化返回结果
    targetLength <- list()
    # run in same chr
    for(i in 1:length(chrGroup)){
        # 靶向 chr 进行计算
        targetChrIdx <- which(peaks[,1]==chrGroup[i])
        if(length(targetChrIdx)>0){
            # 提取特定 chr 的区间
            targetPeaks <- peaks[targetChrIdx,]
            
            start <- targetPeaks[, 2]
            end <- targetPeaks[, 3]
            # 因为输入的是排序后的，所以使用 i+1 start 减去 i end，就是距离
            start <- start[-1]
            end <- end[-length(end)]
            # 计算距离
            distTmp <- start-end
            if(any(distTmp<0)){
                less0Idx <- which(distTmp<0)
                distTmp[less0Idx] <- 0
            }
            targetLength[[i]] <- distTmp
        }else{
            targetLength[[i]] <- NA
        }
    }
    if(unit[1]=="kb")
    return(unlist(targetLength)/1000)
    if(unit[1]=="bp")
    return(unlist(targetLength))
}
