#' @TODO 调用bedtools进行区间合并
#' 替换原来的mergePeaks2
#' @param regions 需要合并的区间
#' @param mergeDis bedtools merge 的 -d 参数，如果两个区间的 boundary 距离小于 mergeDis，则合并
#' @param tmpFile 中间文件的路径，最好设定一下。如果使用默认的tmp，不能同时运行多个 mergePeaks 相关的函数，会冲突
#' @param outFile 合并的区间文件，如果为NULL，则为 $tmpFile.merged，例如/pub6/temp/lncRNATarPattern/tmp/tmp.bed.merged
#' @returnType data.frame
#' @return 合并后的区间
#'
#' @author ZGX
mergeRegions <- function(regions=NULL, mergeDis=1000, tmpFile="/pub6/temp/lncRNATarPattern/tmp/tmp.bed", outFile=NULL){
  print(tmpFile)
	# 如果tmpFile存在则删除
  if(file.exists(tmpFile)){
    system(paste("rm -f ", tmpFile, sep=""))
    print("rm tmp files")
  }
	# 输出区间至tmpFile
  print("reading and writing tmp files ...")
  writeTable(regions, tmpFile)
	# 调用bedtools进行排序
  print(paste("/pub5/xiaoyun/BioSoftware/bedtools2/bin/sortBed -i ", tmpFile, " > ", paste(tmpFile, "sort", sep="."), sep=""))
  system(paste("/pub5/xiaoyun/BioSoftware/bedtools2/bin/sortBed -i ", tmpFile, " > ", paste(tmpFile, "sort", sep="."), sep=""))
	# 判断是否提供输出路径
  if(is.null(outFile))
    outFile <- paste0(tmpFile, ".merged")
	# 调用bedtools进行合并
  print(paste("/pub5/xiaoyun/BioSoftware/bedtools2/bin/bedtools merge -i ", paste(tmpFile, "sort", sep="."), " -d ", mergeDis, " > ", outFile, sep=""))
  system(paste("/pub5/xiaoyun/BioSoftware/bedtools2/bin/bedtools merge -i ", paste(tmpFile, "sort", sep="."), " -d ", mergeDis, " > ", outFile, sep=""))
	# 读取合并后的结果
  resArr <- read.table(outFile, sep="\t", header=FALSE, stringsAsFactors=FALSE)
  return(resArr)
}

## 合并 peaks
# 调用 bedtools 进行merge
# peakFiles, 字符串向量，合并那些bed文件
# mergeDis, bedtools merge 的 -d 参数，如果两个区间的 boundary 距离小于 mergeDis，则合并
# fileName, 保存的文件
# tmpFile, 中间文件的路径，最好设定一下。如果使用默认的tmp，不能同时运行多个 mergePeaks 相关的函数，会冲突
# 返回所有peaks的宽度
# mergePeaks <- function(peakFiles, mergeDis=1000, fileName="/pub5/xiaoyun/Jobs/temp/tmp.merged.peak.1kb.bed", tmpFile="/pub5/xiaoyun/Jobs/temp/tmp.bed"){
#   widthList <- list()
#   print(tmpFile)
#   if(file.exists(tmpFile)){
#     system(paste("rm -f ", tmpFile, sep=""))
#     print("rm tmp files")
#   }
#   print("reading and writing tmp files ...")
#   for(i in 1:length(peakFiles)){
#     #print(peakFiles[i])
#     tmp <- read.table(peakFiles[i], header=FALSE, sep="\t")
#     if(tmp[1,2]=="start"){
#       print("Headers, re-read.table")
#       tmp <- read.table(peakFiles[i], header=TRUE, sep="\t")

#     }
#     if(dim(tmp)[2]<4){
#       tmp <- data.frame(tmp, "*")
#     }else{
#       tmp <- tmp[,1:4]
#       tmp[,4] <- "*"
#     }
#     #print(head(tmp))
#     write.table(tmp, tmpFile, quote=FALSE, row.names=FALSE, col.names=FALSE, sep="\t", append=TRUE)
#     widthList[[i]] <- tmp[,3]-tmp[,2]
#   }
#   #print(paste("/pub5/xiaoyun/BioSoftware/bedtools2/bin/sortBed -i ", tmpFile, " > ", paste(tmpFile, "sort", sep="."), sep="")
#   print(paste("/pub5/xiaoyun/BioSoftware/bedtools2/bin/sortBed -i ", tmpFile, " > ", paste(tmpFile, "sort", sep="."), sep=""))
#   system(paste("/pub5/xiaoyun/BioSoftware/bedtools2/bin/sortBed -i ", tmpFile, " > ", paste(tmpFile, "sort", sep="."), sep=""))
#   print(paste("/pub5/xiaoyun/BioSoftware/bedtools2/bin/bedtools merge -i ", paste(tmpFile, "sort", sep="."), " -d ", mergeDis, " > ", fileName, sep=""))
#   #print(paste("/pub5/xiaoyun/BioSoftware/bedtools2/bin/bedtools merge -i ", paste(tmpFile, "sort", sep="."), " -d ", mergeDis, " > ", fileName, sep=""))
#   system(paste("/pub5/xiaoyun/BioSoftware/bedtools2/bin/bedtools merge -i ", paste(tmpFile, "sort", sep="."), " -d ", mergeDis, " > ", fileName, sep=""))

#   widthDistribution <- unlist(widthList)
#   widthDistribution
# }
