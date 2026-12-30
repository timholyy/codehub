#' @TODO 简单散点图
#http://www.statmethods.net/graphs/scatterplot.html
# inputData, 两列
# outputFile
# inputCols
#
# fitLines
#
simpleSatter <- function(inputData, outputFile, inputCols, scatter.smooth=TRUE, main=""){
  pdf(outputFile)
  scatter.smooth(inputData[,1],inputData[,2], main=main, pch=16, col=inputCols, xlab=colnames(inputData)[1], ylab=colnames(inputData)[2])
  dev.off()
}

#https://flowingdata.com/2010/03/29/how-to-make-a-scatterplot-with-a-smooth-fitted-line/
