

## 画 basic 密度图
# 对数据不做任何处理，对图画边界不做修剪
# x.list :list，内含数字向量, list 必须有名字
basicDensityPlot <- function(x.list, fileName, legend=FALSE, legendPos="topleft", xcols="C2", xcol.idx=1:5, lwd=2, maxDensityLine=TRUE, main="", ylab="density", xlab="x"){
  naCounts <- sapply(lapply(x.list, is.na), sum)
	if(any(naCounts>0)){
		# 有的时候会有NA，因此需要使用na.omit过滤才成
		print(" contains NAs")
		print(naCounts)
		densityList <- lapply(lapply(x.list, na.omit), density)
	}else{
		densityList <- lapply(x.list, density)
	}
  xValueRange <- sapply(1:length(densityList), function(i){
    xValue <- range(densityList[[i]]$x)
  })
  yValueRange <- sapply(1:length(densityList), function(i){
    # 获取 density 对象的最大密度所对应的y值
    yValue <- range(densityList[[i]]$y)
  })
  xlimTmp <- unlist(xValueRange)
  xlim <- c(min(xlimTmp), max(xlimTmp))

  ylimTmp <- unlist(yValueRange)
  ylim <- c(min(ylimTmp), max(ylimTmp))

  pdf(fileName)
  # 使用组长收集的.XClolors部
  if(!is.null(xcols)){
    .XColors(xcols)
    plot(densityList[[1]],xlim=xlim, ylim=ylim, ylab=ylab,xlab=xlab,main=main, type="n")
    sapply(1:length(densityList), function(i){
      lines(densityList[[i]], col=xcol.idx[i],lwd=lwd)
    })
    legend(legendPos, names(x.list), col=xcol.idx, fill=xcol.idx, border=FALSE)
  }else{
    print("no xcols input, not availible")
  }
  dev.off()
  print("plot complete")
}
