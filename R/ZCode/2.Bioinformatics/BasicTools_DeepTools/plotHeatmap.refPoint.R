#' @TODO 利用 DeepTools 绘制特定区间的信号模式热图
#' @param input.gz.file 输入 computeMatrix 计算结果
#' @param clusterNum kmeans聚类的类数量，设为 NULL 不聚类
#' @param sortSample 基于哪些样本排序，设为 NULL 不排序。排序时使用的是每个区间信号的 means
#' @param sortUsing 基于什么方式排序，mean, median, max, min, sum, region_length
#' @param colorMap 颜色模板
#' Available values can be seen here: http://matplotlib.org/users/colormaps.html
#' The available options are: ‘Spectral’, ‘summer’, ‘coolwarm’, ‘Set1’, ‘Set2’, ‘Set3’, ‘Dark2’, ‘hot’, ‘RdPu’, ‘YlGnBu’, ‘RdYlBu’, ‘gist_stern’, ‘cool’, ‘gray’, ‘GnBu’, ‘gist_ncar’, ‘gist_rainbow’, ‘Wistia’, ‘CMRmap’, ‘bone’, ‘RdYlGn’, ‘spring’, ‘terrain’, ‘PuBu’, ‘spectral’, ‘gist_yarg’, ‘BuGn’, ‘bwr’, ‘cubehelix’, ‘YlOrRd’, ‘Greens’, ‘PRGn’, ‘gist_heat’, ‘Paired’, ‘hsv’, ‘Pastel2’, ‘Pastel1’, ‘BuPu’, ‘copper’, ‘OrRd’, ‘brg’, ‘gnuplot2’, ‘jet’, ‘gist_earth’, ‘Oranges’, ‘PiYG’, ‘YlGn’, ‘Accent’, ‘gist_gray’, ‘flag’, ‘BrBG’, ‘Reds’, ‘RdGy’, ‘PuRd’, ‘Blues’, ‘Greys’, ‘autumn’, ‘pink’, ‘binary’, ‘winter’, ‘gnuplot’, ‘RdBu’, ‘prism’, ‘YlOrBr’, ‘rainbow’, ‘seismic’, ‘Purples’, ‘ocean’, ‘PuOr’, ‘PuBuGn’, ‘nipy_spectral’, ‘afmhot’
#' @param refPointLabel x轴描述
#' @param xAxisLabel x轴描述
#' @param inputLabels 输入文件的labels，这个将作为列名输出，如果为空，则使用文件名
#' samplesLabel Labels for the samples. This will then be passed to plotHeatmap and plotProfile. The default is to use the file name of the sample. The sample labels should be separated by spaces and quoted if a label itselfcontains a space E.g. –samplesLabel label-1 “label 2”
#' @param plotFileFormat Possible choices: png, pdf, svg, eps, plotly
#' @param border whether black box around heatmaps
#'
#' @returnType list
#' @return 运行结果和运行指令
#' 输出的文件名和input.gz.file一样，只是扩展名改掉了，而且是在同一目录中
#'
#' @author 张冠雄
#

plotHeatmap.refPoint <- function(input.gz.file=NULL, clusterNum=NULL, sortSample=NULL, outDir=NULL, sortUsing="max", sortDirection=c("descend", "ascend"), inputLabels=NULL, colorMap="OrRd", refPointLabel="mid", xAxisLabel="'distance (bp)'", plotFileFormat="eps", zMin=NULL, zMax=NULL, border=FALSE){
  # 输出文件
  out.pdf.file <- gsub(".gz", paste0(".",plotFileFormat), input.gz.file)
  #paste0(gsub(".gz", suffix, input.gz.file), ".pdf")
  out.region.file <- gsub(".gz", ".bed", input.gz.file)
  out.matrix.file <- gsub(".gz", ".tab", input.gz.file)
  if(!is.null(outDir)){
    out.pdf.file <- paste0(outDir, basename(out.pdf.file))
    out.region.file <- paste0(outDir, basename(out.region.file))
    out.matrix.file <- paste0(outDir, basename(out.matrix.file))
  }
  colorMap <- paste(colorMap, collapse=" ")
  runCmd <- paste("plotHeatmap -m", input.gz.file, "-out", out.pdf.file, "--colorMap", colorMap, "--outFileSortedRegions", out.region.file, "--outFileNameMatrix ", out.matrix.file, "--refPointLabel", refPointLabel, "--xAxisLabel", xAxisLabel, "--plotFileFormat", plotFileFormat, "--whatToShow 'plot, heatmap and colorbar' --legendLocation lower-center")
  if(!is.null(clusterNum))
    runCmd <- paste(runCmd, paste("--kmeans", clusterNum))
  if(!is.null(sortSample))
    runCmd <- paste(runCmd, paste("--sortUsing", sortUsing, "--sortRegions", sortDirection[1], "--sortUsingSamples", paste(sortSample, collapse=" ")))
  if(!is.null(inputLabels))
    runCmd <- paste(runCmd, "--samplesLabel", paste(inputLabels, collapse=" "))
  if(!is.null(zMin))
    runCmd <- paste(runCmd, paste("--zMin", zMin))
  if(!is.null(zMax))
    runCmd <- paste(runCmd, paste("--zMax", zMax))
  if(border){
    print("Add black box around heatmaps")
  }else{
    runCmd <- paste(runCmd, "--boxAroundHeatmaps no")
  }
  runStat <- system(runCmd)
  reList <- list(runStat=runStat, runCmd=runCmd)
  return(reList)
}
