#' @TODO 计算全基因组差异的peaks，基于ChIPCompDiff包(需要重写)
#' @param 
#' @param 
#' @param 
#' @returnType
#' @return
#'
#' @author ZGX
## @@ 
# 对 getDiff 的进一步封装
# inputDir, 搜索范围
# cond1Cells, cond2Cells, 两个条件的细胞系
# signal, 对什么信号搜索，例如H3K27me3
# cond1MergedPeakName, cond2MergedPeakName, cond1和cond2的merged后的peaks文件，合并后的peaks文件路径，例如/pub5/xiaoyun/Jobs/temp/merged.peak.1kb.bed
# cond1List, cond2List, 包含read counts的list，在函数内部将会处理为矩阵
# fileType1="bam", 基于文件类型搜索，此处一般用作ChIP的bam文件
# fileType2="bed", 基于文件类型搜索，此处一般用作ChIP的peak文件
# condName=c("high", "low"), 两组样本的treatment
# 返回list，元素均是list，包含各个信号的差异peak和差异id
ChIPCompDiff <- function(inputDir, cond1Cells, cond2Cells, signal="H3K27me3", cond1MergedPeakName="/pub5/xiaoyun/Jobs/temp/cond1.merged.peak.1kb.bed", cond2MergedPeakName="/pub5/xiaoyun/Jobs/temp/cond2.merged.peak.1kb.bed", fileType1="bam", fileType2="bed", condName=c("high", "low")){
#   # 获取匹配的细胞系
#   matchedCond1Cells <- getMatchedCells(inputDir, cond1Cells, fileType1="bam", fileType2="bed", ifInput=TRUE, signal)
#   matchedCond2Cells <- getMatchedCells(inputDir, cond2Cells, fileType1="bam", fileType2="bed", ifInput=TRUE, signal)
#   # 获取匹配的细胞系的 chip 文件
#   print("getting condition 1 type 1 files")
#   cond1Type1Files <- getFiles(inputDir, matchedCond1Cells, fileType1, signal)
#   cond1Type1Files <- na.omit(cond1Type1Files)
#   print(length(cond1Type1Files))
#   print("getting condition 2 type 1 files")
#   cond2Type1Files <- getFiles(inputDir, matchedCond2Cells, fileType1, signal)
#   cond2Type1Files <- na.omit(cond2Type1Files)
#   print(length(cond2Type1Files))
#   # 获取匹配的细胞系的 input 文件
#   print("getting input files")
#   cond1InputBamFiles <- getFiles(inputDir, matchedCond1Cells, "bam", "input")
#   cond1InputBamFiles <- na.omit(cond1InputBamFiles)
#   cond2InputBamFiles <- getFiles(inputDir, matchedCond2Cells, "bam", "input")
#   cond2InputBamFiles <- na.omit(cond2InputBamFiles)
#   # 配置 ip 和 ct 文件列表，用于输入ChIPComp软件包
#   ipBamFiles <- c(cond1Type1Files, cond2Type1Files)
#   ctBamFiles <- c(cond1InputBamFiles, cond2InputBamFiles)
#   # 获取 cond1 和 cond2 的 peaks 文件
#   print("getting condition 1 type 2 files")
#   cond1PeakFiles <- getFiles(inputDir, matchedCond1Cells, fileType2, signal)
#   cond1PeakFiles <- na.omit(cond1PeakFiles)
#   print("getting condition 2 type 2 files")
#   cond2PeakFiles <- getFiles(inputDir, matchedCond2Cells, fileType2, signal)
#   cond2PeakFiles <- na.omit(cond2PeakFiles)
#   #print(cond1PeakFiles)
#   #print(cond2PeakFiles)
#   # cond1 的 peaks 原始宽度分布
#   if(length(cond1PeakFiles)>1){
#     cond1WidthDistribution <- mergePeaks(cond1PeakFiles, fileName=cond1MergedPeakName)
#     print("print condition 1 raw width distribution")
#     print(summary(cond1WidthDistribution))
#     print(paste("print condition 1 raw width quantile 95 ", quantile(cond1WidthDistribution, 0.95), sep=" "))
#     print(paste("print condition 1 raw width quantile 95 ", quantile(cond1WidthDistribution, 0.85), sep=" "))
#   }else{
#     print("Condition 1 cells number <2. Can not compute using ChIPComp")
#     return("Condition 1 cells number <2. Can not compute using ChIPComp")
#   }
#   # cond2 的 peaks 原始宽度分布
#   if(length(cond2PeakFiles)>1){
#     cond2WidthDistribution <- mergePeaks(cond2PeakFiles, fileName=cond2MergedPeakName)
#     print("print condition 2 raw width distribution")
#     print(summary(cond2WidthDistribution))
#     print(paste("print condition 2 raw width quantile 95 ", quantile(cond2WidthDistribution, 0.95), sep=" "))
#     print(paste("print condition 2 raw width quantile 95 ", quantile(cond2WidthDistribution, 0.85), sep=" "))
#   }else{
#     print("Condition 2 cells number <2. Can not compute using ChIPComp")
#     return("Condition 2 cells number <2. Can not compute using ChIPComp")
#   }
#   # 获取 cond1 的 merged 后的 peaks
#   cond1MergePeakFile <- read.table(cond1MergedPeakName, header=FALSE, sep="\t")
#   if(dim(cond1MergePeakFile)[2]<4){
#     cond1MergePeakFile <- data.frame(cond1MergePeakFile, "*")
#   }else{
#     cond1MergePeakFile <- cond1MergePeakFile[,1:4]
#   }
#   colnames(cond1MergePeakFile) <- c("chr", "start", "end", "strand")
#   # cond1 的 peaks merge 后的宽度分布
#   print("print condition 1 merged width distribution")
#   mergedCond1WidthDistribution <- cond1MergePeakFile[,3]-cond1MergePeakFile[,2]
#   print(summary(mergedCond1WidthDistribution))
#   print(paste("print condition 1 merged width quantile 95 ", quantile(mergedCond1WidthDistribution, 0.95), sep=" "))
#   print(paste("print condition 1 merged width quantile 95 ", quantile(mergedCond1WidthDistribution, 0.85), sep=" "))
#   # 获取 cond2 的 merged 后的 peaks
#   cond2MergePeakFile <- read.table(cond2MergedPeakName, header=FALSE, sep="\t")
#   if(dim(cond2MergePeakFile)[2]<4){
#     cond2MergePeakFile <- data.frame(cond2MergePeakFile, "*")
#   }else{
#     cond2MergePeakFile <- cond2MergePeakFile[,1:4]
#   }
#   colnames(cond2MergePeakFile) <- c("chr", "start", "end", "strand")
#   # cond2 的 peaks merge 后的宽度分布
#   print("print condition 2 merged width distribution")
#   mergedCond2WidthDistribution <- cond2MergePeakFile[,3]-cond2MergePeakFile[,2]
#   print(summary(mergedCond2WidthDistribution))
#   print(paste("print condition 2 merged width quantile 95 ", quantile(mergedCond2WidthDistribution, 0.95), sep=" "))
#   print(paste("print condition 2 merged width quantile 95 ", quantile(mergedCond2WidthDistribution, 0.85), sep=" "))
#   # 配置 peakFiles 文件列表，用于输入ChIPComp软件包
#   peakFiles <- c(rep(cond1MergedPeakName, length(cond1Type1Files)), rep(cond2MergedPeakName, length(cond2Type1Files)))
#   # 配置输入ChIPComp软件包的 conf
#   conf=data.frame(SampleID=1:length(peakFiles), condition=c(rep(condName[1], length(cond1Type1Files)), rep(condName[2], length(cond2Type1Files))), factor=rep(signal, length(c(cond1Type1Files, cond2Type1Files))), ipReads=ipBamFiles, ctReads=ctBamFiles, peaks=peakFiles)
#   # 配置输入ChIPComp软件包的 design
#   design <- as.data.frame(lapply(conf[, c("condition","factor")], as.numeric))-1
#   design <- as.data.frame(model.matrix(~condition, design))

#   library(ChIPComp)
#   # 计数
#   countSet <- makeCountSet(conf, design, filetype="bam", species="hg19", binsize=1000)
#   # Currently, if filetype is ”bam”, it is not necessary to specify species. However, if filetype is ”bed”, we need to
#   # specify species either ”hg19” or ”mm9”. We could explore the correlation between ChIP sample and control sample.
#   ## 有错，很奇怪，输入对象名报错，但names它却有东西。。。
#   #countSet
#   # Error in .Method(..., na.last = na.last, decreasing = decreasing) : 
#   #  argument 1 is not a vector
#   # 求差异
#   countSetComp <- ChIPComp(countSet)
#   countSetComp
}

