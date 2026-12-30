#' @TODO 利用ggplot输出饼图
#' @param inputArr 输入矩阵，至少包含两列，且命名为Type和Value
# > inputArr
#                   Type      Value
# 1    Metastasis_status 1.00000000
# 2               Age_65 1.00000000
# 3             TU_CD163 1.00000000
# 4          TU_CD3+PD1+ 0.95238095
# 5                  CEA 0.76923077
#' @param outfile 输出文件路径，如果为NULL，则返回ggplot对象
#' @param scale_fill_manual 是否手动指定填充颜色
#' @param title 标题
#' @returnType
#' @return
#'
#' @author ZGX


pie_ggplot <- function(inputArr=NULL, outfile=NULL, title=NULL, scale_fill_manual=NULL, fontsize=11){
  library(ggplot2)
  library(grid)
  # 利用ggplot2系统生成饼图需要两步
  # 首先生成barplot，随后进行极坐标转换即可
  # 生成条形图
  barplot_ggobj <- ggplot(inputArr, aes(x="", y=Value, fill=Type)) + geom_bar(width = 1, stat = "identity")
  # 是否添加标题
  if(!is.null(title))
    barplot_ggobj <- barplot_ggobj + labs(title=title)
  # 设定主题
  barplot_ggobj <- barplot_ggobj + theme_void(base_size=fontsize)
  # 是否手动设定fill颜色
  if(!is.null(scale_fill_manual))
    barplot_ggobj <- barplot_ggobj + scale_fill_manual(breaks=scale_fill_manual$breaks, values=scale_fill_manual$values)
  # 转换极坐标生成饼图
  pie_ggobj <- barplot_ggobj + coord_polar("y", start=0)
  # 返回ggplot对象或者输出文件
  if(is.null(outfile)){
    return(pie_ggobj)
  }else{
    pdf(outfile)
    grid.draw(pie_ggobj)
    dev.off()
  }
}
