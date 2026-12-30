###############################################################################
# OK: Add comment
#
# Author: xiaoyun
###############################################################################


#' density line for a list of numeric vector
#' @param x.list :list, numeric vector, must contain names used for showing the legends
#' @param xlim : c(0,1), control the x axis
#' @param ylim : c(0,1) control the y axis
#' @param cols : the line colors if using areaFill, then the line color must be black
#' @param lwd : line width
#' @param transparent : the transparent degree
#' @param areaCols : the area colors
#' @param areaFill : whether fill the area under each density line using areaCols
#' @maxDensityLine : 是否在最大密度的位点添加一条数线，并标记出最大密度对应的x值。注意，使用此参数时，需要areaFill=FALSE
#' @param xlab :
#' @param ylab
#' @param main
#' @returnType
#' @return
#'
#' @author xiaoyun
#' @export
densityLines.xiao <- function(x.list, xlim=NULL, ylim=NULL,
cols=sample(colors(), length(x.list)), lwd=2, transparent=0.5,
areaCols=cols, areaFill=TRUE, maxDensityLine=FALSE,
xlab="", ylab="", main=""){
  library(scales)
  cols <- alpha(cols, transparent)
  areaCols <- alpha(areaCols, transparent)
  d1 <- lapply(x.list, density)
  plot(d1[[1]],xlim=xlim, ylim=ylim, ylab=ylab,xlab=xlab,main=main, type="n")
  # 因为画板是基于第一个density的，因此text的y设置为画板y轴大小的0.03，即在画板底部
  text.y <- max(d1[[1]]$y)*0.03
  if(areaFill){
    sapply(1:length(d1), function(i){
      polygon(d1[[i]]$x,d1[[i]]$y,col=areaCols[i],border=NA);
    })
    sapply(1:length(d1), function(i){
      lines(d1[[i]], lwd=lwd)
    })
  legend("topleft", names(x.list), col=areaCols, fill=areaCols)
  }else{
    sapply(1:length(d1), function(i){
      lines(d1[[i]], col=cols[i],lwd=lwd)
      if(maxDensityLine){
	# 获取 density 对象的最大密度所对应的x值
	maxDensity <- d1[[i]]$x[which.max(d1[[i]]$y)]
	# 在最大密度处（峰值处）添加一条数线
	abline(v=maxDensity, col=cols[i])
	# 并标记出最大密度对应的x值，标记出的x值取小数点后两位有效数字
	text(maxDensity, text.y, labels=as.expression(round(maxDensity, digits=2)))
      }
    })
    legend("topleft", names(x.list), col=cols, fill=cols)
  }
  box()
}
