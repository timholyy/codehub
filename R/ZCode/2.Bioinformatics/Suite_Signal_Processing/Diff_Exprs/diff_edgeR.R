#' @TODO 计算样本间差异--edgeR (测序数据)（未整理）
# countsArr, read counts矩阵
# group, countsArr相应的细胞系分组
# cutoff, 对adj.P.Val进行阈值卡定
# 返回list，元素均是矩阵，其一为差异的peak，其二为topResults
diff_edgeR <- function(countsArr, group, cutoff=0.05){
  library(edgeR)
  y <- DGEList(counts=countsArr, group=group)
  y <- calcNormFactors(y)
  print(paste("if countsArr exists NA", sum(apply(countsArr, 2, function(x) sum(is.na(x))))))
  
  # 利用qCML方法估计共同的离散度
  y <- estimateCommonDisp(y)
  # 然后计算tagwise的离散度
  y <- estimateTagwiseDisp(y)
  # 完成基于负二项分布精确性检验
  # 因为人类，所以使用经验得到的bcv值
  bcv <- 0.4
  et <- exactTest(y, dispersion=bcv^2)
  topResult <- topTags(et, n=dim(countsArr)[1])$table
  topPeaks <- rownames(topResult)
  exIdx <- which(topResult$FDR<cutoff)
  peakIdx <- topPeaks[exIdx]
  reList <- list(peakIdx, topResult)
  names(reList) <- c("idx", "diffTable")
  reList
}
