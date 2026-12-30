#' @TODO 画密度图，在每条density的最大位置处，添加了一条垂线，并注明该垂线所在位置的x值
#' @param  x.list  输入的数值型 list，要求必须有 name
#' @param  fileName  输出文件名，如果为 NULL 则不输出文件，默认 NULL
#' @param  legend  是否绘制图例，默认 TRUE
#' @param  legendPos  图例位置，默认 topleft
#' @param  cols  颜色，默认 set1col7
#' @param  notNeg  是否不显示负数部分，默认 TRUE
#' @param  lwd  线的宽度，默认 3
#' @param  maxDensityLine  是否在密度最大的位置添加竖线，注意最多只会添加两条，默认 TRUE
#'
#' @returnType list
#' @return density 对象 list
#'
#' @author ZGX


getDensityPlot <- function(x.list = NULL, fileName = NULL, legend = TRUE, legendPos = "topleft", cols = set1col7, notNeg = TRUE, lwd = 3, maxDensityLine = TRUE, main = "Width Density", ylab = "Density", xlab = "Width", x.scale=5, y.scale=1.2){
  # 计算密度
  densityList <- lapply(x.list, density)
  # 获取 density 对象的最大密度所对应的x值
  maxDensityX <- sapply(1:length(densityList), function(i){
    maxDensity <- densityList[[i]]$x[which.max(densityList[[i]]$y)]
  })
  # 获取 density 对象的最大密度所对应的y值
  maxDensityY <- sapply(1:length(densityList), function(i){
    maxDensity <- max(densityList[[i]]$y)
  })
  # 是否输出文件
  if(!is.null(fileName))
    pdf(fileName)
  # 获取最大边界，以防有的密度曲线超出画板
  xmax <- max(unlist(maxDensityX))*x.scale
  ymax <- max(unlist(maxDensityY))*y.scale
  xmin <- min(unlist(maxDensityX))*x.scale
  ymin <- min(unlist(maxDensityY))*y.scale
  # 是否不要负数部分
  if(notNeg){
    xlim <- c(0, xmax)
    ylim <- c(0, ymax)
  }else{
    xlim <- c(xmin, xmax)
    ylim <- c(ymin, ymax)
  }
  # 初始化画板
  plot(densityList[[1]],xlim=xlim, ylim=ylim, ylab=ylab,xlab=xlab,main=main, type="n")
  # 画图
  sapply(1:length(densityList), function(i){
    lines(densityList[[i]], col=cols[i],lwd=lwd)
  })
  # 是否在密度最大的位置添加竖线
  if(maxDensityLine){
    # 获取 density 对象的最大密度所对应的x值
    textXMax <- max(unlist(maxDensityX))
    textXMin <- min(unlist(maxDensityX))
    # text的y设置为画板y轴大小的0.03，即在画板底部
    text.y <- 0.03*ylim[2]
    # 在最大密度处（峰值处）添加一条数线
    abline(v=c(textXMax, textXMin), col=cols[c(which.max(maxDensityX), which.min(maxDensityX))])
    # 并标记出最大密度对应的x值，标记出的x值取小数点后两位有效数字
    text(c(textXMax, textXMin), text.y, labels=as.expression(round(c(textXMax, textXMin), digits=2)))
  }
  # 是否绘制图例
  if(legend)
    legend(legendPos, names(x.list), col=cols, fill=cols, border=FALSE)
  # 是否输出文件
  if(!is.null(fileName))
    dev.off()
  return(densityList)
}
