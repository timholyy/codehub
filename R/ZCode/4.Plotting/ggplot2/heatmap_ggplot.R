#' @TODO 利用ggplot输出简单热图
#' @param tmpArr 输入的数据矩阵
#' @returnType
#' @return
#'
#' @author ZGX
#' NOTE
# plotHeatmap_ggplot_ggigle <- function(tmpArr=NULL, outfile=outfile){
#   library(ggplot2)
#   library(grid)
#   library(gridExtra)
#   library(RColorBrewer)
#   ggplot.totalCorArr2 <- ggplot(tmpArr, aes(x=input, y=type)) +
#     geom_tile(aes(fill = log2oddsRatio), color = "white") +
#     geom_text(aes(label=ptext))+
#     scale_fill_gradient2(low = "steelblue", mid = "white", high = "red")
#   ggplot.totalCorArr2 <- ggplot.totalCorArr2+theme_light_rotate45
#
#   png(outfile)
#   grid.draw(ggplot.totalCorArr2)
#   dev.off()
# }
