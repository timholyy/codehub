#' @TODO 取渐变色
#' @param  color_space 输入渐变的颜色范围，长度至少为2的向量
#' @param  resolution 将color_space分割为多少个颜色
#' @returnType character
#' @return 颜色向量
#'
#' @author ZGX
gradientColors <- function(color_space=NULL, resolution=100) {
	#resolution：数值越大颜色越精细
	#产生主色渐变颜色函数
	ccc <- colorRampPalette(color_space, space='rgb', bias=1)
	cols <- ccc(resolution)
	return(cols)
}
