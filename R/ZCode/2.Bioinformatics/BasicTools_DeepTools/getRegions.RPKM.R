#' @TODO 利用 DeepTools 计算给定区间的信号强度，并输出在这些样本中的相关性
#' @param inputRegions 需要计算的区间
#' @param inputFiles 输入 bigwig 文件，必须有名字
#' @param filePrefix 输出文件的文件名前缀
#' @param inputLabels 输入文件的labels，这个将作为列名输出，如果为空，则使用文件名
#' @param fileType 文件类型
#' @param outDir 设置 DeepTools 输出目录
#' @returnType list
#' @return 特定区间的在特定样本中的信号值，如果输入的 bamFiles 有多个，则 list 元素的 names 与 bamFiles 的相同
#' 注意，这里的相关性是利用 spearman 计算的
#' @author 张冠雄
#
multiBigwigSummary <- getRegions.RPKM <- function(inputFiles=NULL, inputRegions=NULL, outDir="/pub6/temp/lncRNATarPattern/revising20180310/S0.Data/lncbs.levels/", filePrefix="regions", inputLabels=NULL, fileType="bigWig"){
  # 输出需要计算的区间
  out.bed <- paste0(outDir, filePrefix, ".bed")
  writeTable(inputRegions, out.bed)
  # 检查文件
  if(all(file.exists(inputFiles))){
    inputBigWig <- paste(inputFiles, collapse=" ")
    # 获取输出文件
    out.npz <- paste0(outDir, filePrefix, ".npz")
    out.count.tab <- paste0(outDir, filePrefix, ".scores.tab")
    out.scatterplot.png <- paste0(outDir, filePrefix, ".scatterplot.png")
    out.heatmap.png <- paste0(outDir, filePrefix, ".heatmap.png")
    out.corArr <- paste0(outDir, filePrefix, ".corArr.tab")
    # 获取计算指令
    computeCmd <- plotCmd.heatmap <- plotRes.scatterplot <- c()
    if(is.null(inputLabels)){
      computeCmd <- paste0("multiBigwigSummary BED-file -b ", inputBigWig, " -o ", out.npz, " --numberOfProcessors 16 --outRawCounts ", out.count.tab, " --BED ", out.bed)
    }else{
      inputLabels <- paste(inputLabels, collapse=" ")
      computeCmd <- paste0("multiBigwigSummary BED-file -b ", inputBigWig, " -o ", out.npz, " --labels ", inputLabels, " --numberOfProcessors 16 --outRawCounts ", out.count.tab, " --BED ", out.bed)
    }
    plotCmd.heatmap <- paste0("plotCorrelation -in ", out.npz, " --corMethod spearman --skipZeros --whatToPlot heatmap --colorMap Blues --plotNumbers -o ", out.heatmap.png)
    plotCmd.scatterplot <- paste0("plotCorrelation -in ", out.npz, " --corMethod spearman --skipZeros --whatToPlot scatterplot --removeOutliers -o ", out.scatterplot.png)
    # 运行
    computeRes <- system(computeCmd)
    plotRes.heatmap <- system(plotCmd.heatmap)
    plotRes.scatterplot  <- system(plotCmd.scatterplot)
    # 返回运行结果
    runStat <- c(computeRes, plotRes.heatmap, plotRes.scatterplot)
    names(runStat) <- c("computeRes", "plotRes.heatmap", "plotRes.scatterplot")
    # 返回运行指令
    runCmd <- c(computeCmd, plotCmd.heatmap, plotCmd.scatterplot)
    names(runCmd) <- c("computeCmd", "plotCmd.heatmap", "plotCmd.scatterplot")
    # 合并为 list 并返回
    reList <- list(runStat=runStat, runCmd=runCmd)
    return(reList)
  }else{
    print("Some files not exist")
    print(inputFiles[which(!file.exists(inputFiles))])
    return(NA)
  }
}


