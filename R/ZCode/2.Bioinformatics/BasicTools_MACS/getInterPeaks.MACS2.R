#' @TODO 提取两个peaks文件中交集的部分
# 注意这个放到codelibr里面
# 基于 MACS2 返回的 peaks 文件，提取两个探针集合中相同的部分
#
#
getInterPeaks <- function(peakFile1, peakFile2, skip=26, header=TRUE){
  # peakFile1 <- "/pub5/xiaoyun/BigData/Temp/ChIRP/HCT116/ChIRP-Seq/SNHG1/GSE85842/GSM2285444/5.MACS/GSM2285444_peaks.xls"
  # peakFile2 <- "/pub5/xiaoyun/BigData/Temp/ChIRP/HCT116/ChIRP-Seq/SNHG1/GSE85842/GSM2285443/5.MACS/GSM2285443_peaks.xls"
  # 注意，MACS2输出的 _peaks.xls 文件实际上是 txt 文件，因此只用 read.table 就能读取了
  # _peaks.xls文件的前 26 行都是 MACS2 运行的相关参数，因此读取的时候跳过
  # 第 27 行为 colnames，因此 skip=26, header=TRUE
  peak1 <- read.table(peakFile1, skip=skip, header=header)
  peak2 <- read.table(peakFile2, skip=skip, header=header)
  # chromosome name
  # start position of peak
  # end position of peak
  # length of peak region
  # absolute peak summit position
  # pileup height at peak summit, -log10(pvalue) for the peak summit (e.g. pvalue =1e-10, then this value should be 10)
  # fold enrichment for this peak summit against random Poisson distribution with local lambda, -log10(qvalue) at peak summit
  # Coordinates in XLS is 1-based which is different with BED format.
  # 构建 tmp 对象进行交集计算
  peak1.tmp <- peak1[,1:4]
  peak2.tmp <- peak2[,1:4]
  peak1.tmp[,4] <- "*"
  peak2.tmp[,4] <- "*"
  # 计算交集
  intersectRegion <- overlapRegion(peak1.tmp, peak2.tmp)
  # 提取相交的部分作为输出
  intersectRegion.tmp <- intersectRegion[,c("seqnames", "OLstart", "OLend", "strand", "OLpercQ", "OLpercS", "Qindex", "Sindex", "Qstart", "Qend", "Sstart", "Send")]
  intersectRegion.tmp[,"Qindex"] <- peak1[intersectRegion$Qindex, c("abs_summit")]
  intersectRegion.tmp[,"Sindex"] <- peak2[intersectRegion$Sindex, c("abs_summit")]
  colnames(intersectRegion.tmp) <- c("chr", "start", "end", "strand", "OLpercQ", "OLpercS", "abs_summitQ", "abs_summitS", "Qstart", "Qend", "Sstart", "Send")
  intersectRegion.res <- unique(intersectRegion.tmp)
  return(intersectRegion.res)
}
