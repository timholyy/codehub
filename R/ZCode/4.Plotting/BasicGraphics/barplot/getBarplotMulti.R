## 对数据进行总体的summary



# main, 得到的barplot中的main将是list的names
getBarplotMulti <- function(dataList, fileName, addText=FALSE, legend=FALSE, legendPos="topleft", inputCols=FantasticFox7, horiz=FALSE, las=2){
  if(is.list(dataList)){
    pdf(fileName)
    for(i in 1:length(dataList)){
      data <- dataList[[i]]
      # 使用组长收集的.XClolors部
      if(!is.null(xcols)){
	.XColors(xcols)
	# 判断是否是矩阵
	if(is.matrix(data) || is.data.frame(data)){
	  # 因为barplot接受的是vectot or matrix
	  # 因此若是data.frame，则转换
	  if(is.data.frame(data)){
	    print("input data.frame, converting...")
	    data <- as.matrix(data)
	  }
	  print("input matrix, plotting...")
	  if(mode(data)!="numeric")
	    mode(data) <- "numeric"
	  # 获取返回的坐标
	  coord <- barplot(data, col=inputCols, horiz=horiz, las=las, beside=TRUE, main=names(dataList)[i], cex.axis=0.8, border=FALSE)
	  # legend为行名
	  if(legend)
	    legend(legendPos, legend=rownames(data), fill=inputCols, border=FALSE)
	  # 是否添加text
	  if(addText)
	    text(as.numeric(coord), as.numeric(data), labels=as.numeric(data))
	}else{
	  print("input vector, plotting...")
	  coord <- barplot(data, col=inputCols, horiz=horiz, las=las, beside=TRUE, main=names(dataList)[i], cex.axis=0.8, border=FALSE)
	  # 是否添加text
	  if(addText)
	    text(as.numeric(coord), data, labels=data)
	  if(legend)
	    legend(legendPos, legend=names(data), fill=inputCols, border=FALSE)
	}
      }else{
	# 不使用组长收集的.XClolors的情况
      }
    }
    dev.off()
    print("plot complete")
  }else{
    print("Error. need input list.")
    return(NULL)
  }

}


# 添加显著性星星
#
#x <- c(1, 4, 5, 10)
#bp <- barplot(x, ylim = c(0, max(x) + 2))
#text(bp, x,
#     labels = symnum(x, cutpoints = c(1, 5, 10),
#     symbols = c("*", "**")), pos = 3)
