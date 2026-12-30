#' @TODO 基于liftOver进行坐标转换
# inputFiles， 需要转换的文件
# 输出文件的目录和 inputFiles 相同
# 返回输出文件路径
liftOver <- function(inputRegions=NULL, chainType=c("hg19ToHg38", "hg38ToHg19"), liftOver_HOME="/IJob/J36/IP.EVO.X1.GIT/IP/0.LibData"){
  # load("/home/sda/ex1T/IPEV/Results/lunwen/RData/pan_cancer_var.RData")
  # liftOver_HOME <- "/sda/projects/RCodes/CodesLibraryData"
  # chainType <- "hg38ToHg19"
  # inputRegions=pan_cancer_var
  library(GenomicRanges)
  library(rtracklayer)
  # 转换区间data.frame ---> GRange对象
  inputGRange <- makeGRangesFromDataFrame(inputRegions, keep.extra.columns=TRUE, ignore.strand=FALSE, starts.in.df.are.0based=FALSE)
  # outFiles <- paste0(inputFiles, ".conv")
  # 提取转换文件over.chain路径
  chainFile <- c()
  if(chainType[1]=="hg19ToHg38")
  chainFile <- paste0(liftOver_HOME, "/hg19ToHg38.over.chain")
  if(chainType[1]=="hg38ToHg19")
  chainFile <- paste0(liftOver_HOME, "/hg38ToHg19.over.chain")
  # 读取转换文件over.chain
  ch <- import.chain(chainFile)
  # necessary
  seqlevelsStyle(inputGRange) <- "UCSC"
  # 转换坐标系
  convs <- liftOver(inputGRange, ch)
  # 转换GRange对象 ---> data.frame
  convs_unlist = unlist(convs)
  convs_unlist_df <- as.data.frame(convs_unlist)
  # 返回结果
  return(convs_unlist_df)
}
