#
## 画出双向 barplot
#
# inputMatrix, 输入矩阵，
#   要求行数等于2，第一行为up，第二行为down，且全是正值
# fileName, 写出的pdf路径
# addText, 是否在每根柱上添加对应的值
# legendText, 图例说明，如果是 NULL，则不添加 legend
# legendPos, legend位置, topleft, topright .etc
# inputCols,
# horiz, 是否水平排布
# main,
getBiBarplot <- function(inputMatrix, fileName, addText=FALSE, legendText=NULL, legendPos="topleft", inputCols=FantasticFox7, horiz=FALSE, las=2, main=""){
  pdf(fileName)
  # 使用组长收集的.XClolors部
  if(!is.null(xcols)){
    .XColors(xcols)
    # 判断是否是矩阵
    if(is.matrix(inputMatrix)){
      print("Input matrix, bidirectional barplot ...")
      if(mode(inputMatrix)!="numeric")
	    mode(inputMatrix) <- "numeric"
      if(horiz){
        # 水平画
      }else{
        # 垂直画
        # 获取ylim
        ylim=c(min(-inputMatrix[2,]), max(inputMatrix[1,]))
        # 画 Up
        coordUp <- barplot(inputMatrix[1,], col=inputCols, horiz=horiz, las=las, beside=TRUE, main=main, cex.axis=0.8, border=FALSE, axes=FALSE, axisnames=FALSE, ylim=ylim)
        # 画 Down
        coordDown <- barplot(-inputMatrix[2,], col=inputCols, horiz=horiz, las=las, beside=TRUE, main=main, cex.axis=0.8, border=FALSE, axes=FALSE, axisnames=FALSE, add=TRUE, ylim=ylim)
        # 左侧 Y 轴
        axis(2, at = c(ylim,0))
        # 添加一条线，在 y=0 处
        abline(h=0)
        # legend为行名
        if(!is.null(legendText))
          legend(legendPos, legend=legendText, fill=inputCols, border=FALSE)
        # 是否添加text
        if(addText){
          text(as.numeric(coordUp), as.numeric(inputMatrix[1,]), labels=as.numeric(inputMatrix[1,]))
          text(as.numeric(coordDown), as.numeric(-inputMatrix[2,]), labels=as.numeric(inputMatrix[2,]))
        }
      }
    }else{
      print("Error! Need matrix ...")
      return(1)
    }
  }else{
    # 不使用组长收集的.XClolors的情况
  }
  dev.off()
  print("plot complete")
}

