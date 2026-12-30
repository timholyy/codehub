#' @TODO 将多个ggplot绘制在同一个画板中(ggarrange)
#' @param  ggobj_list list of ggplot objects
#' @param  outfile 输出文件路径，如果为NULL，则返回排版好的ggarrange对象
#' @param  nrow 排版的行数
#' @param  ncol 排版的列数
#' @param  legend legend位置，如果none，则不输出legend
#' @param  width pdf宽度，只在outfile不为NULL时有效
#' @param  height pdf高度，只在outfile不为NULL时有效
#' @returnType
#' @return
#'
#' @author ZGX
multiplot_ggarrange <- function(ggobj_list=NULL, outfile=NULL, labels="AUTO", ncol=3, nrow=2, legend="bottom", grid_width=rep(1, length(ggobj_list)), grid_height=rep(1, length(ggobj_list)), common.legend=TRUE, width=12, height=7){
  library(ggpubr)
  library(grid)
  # 是否输出legend
  ggplotArrange <- ggarrange(plotlist=ggobj_list, labels=labels, ncol=ncol, nrow=nrow, legend=legend, widths=grid_width, heights=grid_height, common.legend=common.legend)
  # 确保输出路径存在
  checkDir(dirname(outfile))
  # 产生结果图
  ggsave(filename=outfile, plot=ggplotArrange, device="pdf", width=width, height=height)
}
