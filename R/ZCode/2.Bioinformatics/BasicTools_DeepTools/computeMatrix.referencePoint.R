#' @TODO 利用 DeepTools 计算特定区间的信号模式
#' @param inputRegion 输入区间
#' @param inputFiles.bigwig 输入文件，必须为 bigwig
#' @param outFile 输出文件，要求后缀必须为 ".LR.gz"
#' @param width 区间中点上下游扩展的宽度
#' @param binSize 窗口大小，deeptools的默认值似乎是50,这里的默认值设为 10
#' @param referencePoint 参考点，默认 center， 可选 TSS (start), TES (end)
#' @param inputLabels 输入文件的 labels，这个将作为列名输出，如果为空，则使用文件名
#' samplesLabel Labels for the samples. This will then be passed to plotHeatmap and plotProfile. The default is to use the file name of the sample. The sample labels should be separated by spaces and quoted if a label itselfcontains a space E.g. –samplesLabel label-1 “label 2”
#' #' @returnType list
#' @return 运行结果和运行指令
#'
#' @author 张冠雄
#

# 计算候选结合位点的信号模式
computeMatrix.referencePoint <- function(inputRegion=NULL, inputFiles.bigwig=NULL, outFile="out.LR.gz", width=c(1000,1000), inputLabels=NULL, binSize=10, referencePoint="center", threads=24){
  checkDir(dirname(outFile))
  # 输出 bed 文件，和输出的信号矩阵文件*.LR.gz同意目录
  outbed <- paste0(outFile, ".bed")
  writeTable(inputRegion, outbed)
  # 信号文件
  signalFiles <- paste(inputFiles.bigwig, collapse=" ")
  # 构建运行指令
  widthLimit <- paste0(" -b ", width[1], " -a ", width[2])
  runCmd <- paste0("computeMatrix reference-point --referencePoint ", referencePoint, " -R ", outbed, " -S ", signalFiles, widthLimit, " --sortRegions keep --missingDataAsZero -o ", outFile, " -p ", threads, " --binSize ", binSize)
  if(!is.null(inputLabels)){
    inputLabels <- paste(inputLabels, collapse=" ")
    runCmd <- paste(runCmd, "--samplesLabel", inputLabels)
  }
  #print(runCmd)
  runStat <- system(runCmd)
  reList <- list(runStat=runStat, runCmd=runCmd)
  return(reList)
}
