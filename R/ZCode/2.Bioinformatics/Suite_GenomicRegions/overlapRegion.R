#' @TODO 计算两个区间集合的overlap
#' @param queryRegion query区间
#' @param sourceRegion subject区间
#' @param ignore.strand 是否忽略链信息
#' @returnType data.frame
#' @return 两个区间集合的overlap矩阵
#'
#' @author ZGX
overlapRegion <- function(queryRegion=NULL, sourceRegion=NULL, ignore.strand=TRUE){
  # sourceRegion <- ssm_new_unique
  # queryRegion <- exEnhRegions
  library(GenomicRanges)
  # 转换GRanges对象
  queryRegion_GRanges <- makeGRangesFromDataFrame(queryRegion)
  sourceRegion_GRanges <- makeGRangesFromDataFrame(sourceRegion)
  # 提取重叠区间索引
  overlapRegionIdx <- findOverlaps(queryRegion_GRanges, sourceRegion_GRanges, ignore.strand=ignore.strand)
  # 提取重叠区间
  overlaps <- pintersect(queryRegion_GRanges[queryHits(overlapRegionIdx)], sourceRegion_GRanges[subjectHits(overlapRegionIdx)])
  # 提取各自区间坐标
  sourceRegion <- sourceRegion_GRanges[subjectHits(overlapRegionIdx)]
  queryRegion <- queryRegion_GRanges[queryHits(overlapRegionIdx)]
  # 计算各自区间的重叠比例
  overlapPercSource <- width(overlaps)/width(sourceRegion_GRanges[subjectHits(overlapRegionIdx)])
  overlapPercQuery <- width(overlaps)/width(queryRegion_GRanges[queryHits(overlapRegionIdx)])
  # 转换索引到data.frame格式
  overlapRegionIdxArr <- as.data.frame(overlapRegionIdx)
  # 转换重叠区间到data.frame格式
  overlapRegionsArr <- as.data.frame(overlaps, row.names = NULL)
  overlapRegionsArr <- overlapRegionsArr[, c("seqnames", "start", "end", "width", "strand")]
  colnames(overlapRegionsArr)[1] <- "chr"
  # 转换各自区间到data.frame格式
  sourceRegionsArr <- as.data.frame(sourceRegion, row.names = NULL)
  queryRegionsArr <- as.data.frame(queryRegion, row.names = NULL)
  # 只提取"start", "end"
  sourceRegionsArr2 <- sourceRegionsArr[,c("start", "end")]
  queryRegionsArr2 <- queryRegionsArr[,c("start", "end")]
  colnames(sourceRegionsArr2) <- c("startSource", "endSource")
  colnames(queryRegionsArr2) <- c("startQurey", "endQurey")
  # 组合结果矩阵
  resArr <- data.frame(overlapRegionsArr, overlapRegionIdxArr, overlapPercQuery, overlapPercSource, queryRegionsArr2, sourceRegionsArr2)
  return(resArr)
}
# Question: GenomicRanges: identify overlapping regions, get intersection between each overlapping pair and add gene coordinates (start, end, strand and ids)
# https://support.bioconductor.org/p/104993/
