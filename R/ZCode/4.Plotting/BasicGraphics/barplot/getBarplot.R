## 对数据进行总体的summary


# data, 向量或matrix或data.frame
#       要求vector具有names
#       要求matrix具有行名和列名
#       注，matrix 的列名是大组，行名是每个大组中进一步细分的小类
# fileName, 写出的pdf路径
# addText, 是否在每根柱上添加对应的值
# legend, 是否添加legend，
#         虽然是vector时也可以加，但没意义
#         在矩阵时调用，legend为行名
# legendPos, legend位置, topleft, topright .etc
# horiz, 是否水平排布
# beside, 是否beside，若TRUE，则stack，使用 getStackBarplot
# main,
getBarplot <- function(data=NULL, fileName=NULL, addText=FALSE, legend=TRUE, legendPos="topleft", inputCols=FantasticFox7, horiz=FALSE, las=2, main=""){
  if(!is.null(fileName)){
    pdf(fileName)
  }

  if(is.matrix(data)){
  print("input matrix, plotting...")
  # 获取返回的坐标
  coord <- barplot(data, col=inputCols, horiz=horiz, las=las, beside=TRUE, main=main, cex.axis=0.8, border=FALSE)
  # legend为行名
  if(legend)
    legend(legendPos, legend=rownames(data), fill=inputCols, border=FALSE)
  # 是否添加text
  if(addText)
    text(as.numeric(coord), as.numeric(data), labels=as.numeric(data))
  }else{
    print("input vector, plotting...")
    coord <- barplot(data, col=inputCols, horiz=horiz, las=las, beside=TRUE, main=main, cex.axis=0.8, border=FALSE)
    # 是否添加text
    if(addText)
      text(as.numeric(coord), data, labels=data)
    if(legend)
      legend(legendPos, legend=names(data), fill=inputCols, border=FALSE)
  }
  if(!is.null(fileName)){
    dev.off()
  }
  print("plot complete")
}
# 添加显著性星星
#
#x <- c(1, 4, 5, 10)
#bp <- barplot(x, ylim = c(0, max(x) + 2))
#text(bp, x,
#     labels = symnum(x, cutpoints = c(1, 5, 10),
#     symbols = c("*", "**")), pos = 3)
