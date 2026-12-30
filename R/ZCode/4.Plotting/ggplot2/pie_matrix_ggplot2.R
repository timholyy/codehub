#' @TODO 利用ggplot输出pie matrix
#' @param  input 输入矩阵
# > head(input)
#   Marker1    Marker2 variable value
# 1     ADA        aDC      NEG     4
# 2     ADA        aDC       NS     3
# 3     ADA        aDC      POS    14
# 4     ADA Adipocytes      NEG     3
# 5     ADA Adipocytes       NS     2
# 6     ADA Adipocytes      POS    16
#' @param  outfile 输出文件路径，需要给出扩展名，例如 test.pdf
#' @param  xcol 使用哪一列作为x坐标轴
#' @param  ycol 使用哪一列作为y坐标轴
#' @param  color_col 使用哪一列作为颜色列（同时也是分组列）
#' @param  color_space 指定颜色空间，字符型向量，必须有names
# > color_space
#         NEG          NS         POS 
#      "blue" "lightgray"       "red" 
#' @param  count_col 基于哪一列决定扇区大小
#' @param  count_max 全部扇区加和的最大值
#' @param  width 输出pdf的宽
#' @param  height 输出pdf的高
#' @returnType NULL
#' @return
#'
#' @author ZGX
#
pie_matrix_ggplot2 <- function(input=NULL, outfile=NULL, xcol=NULL, ycol=NULL, 
  count_col=NULL, count_max=NULL, color_col=NULL, color_space=NULL,
  width = 13, height = 7){
  # outfile <- "test.pdf"
  # xcol="Marker1"
  # ycol="Marker2"
  # count_col="value"
  # count_max=21
  # color_col="variable"
  # color_space <- c("blue","lightgray","red")
  # names(color_space) <- c("NEG","NS","POS")
  # width = 13
  # height = 7
  library(ggplot2)
  # 创建画板
  draw_expr <- paste0("ggobj <- ggplot(data = input, aes(x = factor(1), y = ", count_col, ", fill = factor(", color_col, "))) +")
  # 绘制barplot
  draw_expr <- paste0(draw_expr, "geom_bar(stat='identity',position = 'stack', color = NA) +")
  # 添加count值的加和范围
  draw_expr <- paste0(draw_expr, "scale_y_continuous(limits = c(0, ", count_max, "), expand=c(0,0)) +")
  # 将条行图转换为饼图
  draw_expr <- paste0(draw_expr, "coord_polar('y') +")
  # 确定x和y轴
  draw_expr <- paste0(draw_expr, "facet_grid(", xcol, "~", ycol, ")")
  # 执行表达式
  eval(parse(text=draw_expr))
  # 设定颜色
  ggobj <- ggobj + scale_fill_manual(limits=names(color_space), values=color_space)
  # 设定主题
  ggobj <- ggobj + theme(axis.text=element_blank(), axis.title = element_blank(), 
      panel.background = element_blank(), panel.grid=element_blank(),
      legend.title=element_blank(), axis.ticks = element_blank(),
      strip.text.y = element_text(angle =0, color="black", size=8, hjust=0), strip.background = element_blank(),#,
      strip.text.x = element_text(color="black", size=7, angle = 90, hjust=0, vjust = 1),# 
      legend.text = element_text(size=10),
      legend.position = "bottom", panel.spacing  = unit(0.01, "lines")) 
  # 输出
  ggsave(filename=outfile, plot = ggobj, width = 13, height = 7)
}
