#' @TODO 生成sunburst (plotly)
#' @param inputArr 输入矩阵,ggplot格式
#' @param outfile 输出文件路径，如果为NULL，则返回ggplot对象
#' @returnType
#' @return
#'
#' @author ZGX
# Date:  Tue Apr 17 18:48:38 2018 ------------------------------
# Function: 将多个ggplot绘制在同一个画板中
#
#
###################################################################
#' @TODO
# Multiple plot function
#
# ggplot objects can be passed in ..., or to plotlist (as a list of ggplot objects)
# - cols:   Number of columns in layout
# - layout: A matrix specifying the layout. If present, 'cols' is ignored.
#
# If the layout is something like matrix(c(1,2,3,3), nrow=2, byrow=TRUE),
# then plot 1 will go in the upper left, 2 will go in the upper right, and
# 3 will go all the way across the bottom.
#
# 使用案例
# plotlist <- list(ggplot.olPerc, ggplot.summitOverlap, ggplot.signalPattern, ggplot.blacklist)
# multiplot(plotlist=plotlist, cols=2)
# ggpubr包中的ggarrange感觉更好
# library(ggpubr)
# ggarrange
#
#
sunburst_plotly <- function(inputArr=NULL, branchvalues="remainder", width=1200, height=1200, fontsize=16){
  # 安装 plotly
  # sudo apt install pandoc phantomjs
  # install(c("webshot", "plotly"))
  library(plotly)
  #plot_obj <- plot_ly(data=inputArr, type="sunburst", branchvalues=branchvalues, width=width, height=height)


  plot_obj <-   plot_ly(
         labels = c(names(parValue), rank_data[,"Type"]),
         parents = c("", "", "", "", rank_data[,"Category"]),
         values = c(0,0,0,0, rank_data[,"Value"]),
         type = 'sunburst',
         branchvalues = 'remainder', width=width, height=height
       )
  plot_obj <- layout(plot_obj, font = list(size=30))
  return(plot_obj )
}
  # p <- plot_ly(
  #   labels = c(names(parValue), rank_data[,"Type"]),
  #   parents = c("", "", "", "", rank_data[,"Category"]),
  #   values = c(0,0,0,0, rank_data[,"Value"]),
  #   type = 'sunburst',
  #   branchvalues = 'remainder', colors="Set1", width=1200, height=1200
  # )
