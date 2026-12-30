#' @TODO 利用ggplot输出线图
#' @param  inputData_ggplot 输入矩阵
# > head(inputData_ggplot)
#   Time Sample RANTES TNF-alpha   CD80 IL-27 IL-23 IL-22 IL-21 Eotaxin  HVEM
# 1 Base    003 251.81      9.55  66.88 34.65     0  1.90     0   16.20 23.12
# 2 Base    009 225.19      4.58  85.73  0.00     0 86.38     0   31.32 27.27
# 3 Two_Weeks    010 258.19      4.58  98.39  0.00     0  0.00     0   22.41 21.73
# 4 Two_Weeks    015 170.66      2.65 106.32  0.00     0  0.00     0   19.11 20.33
# 5 Two_Months    017 206.74      4.58  76.29  0.00     0  0.00     0   30.17 17.53
# 6 Two_Months    018 180.68      3.94 225.69  0.00     0 58.43     0   16.81  8.98
#' @param  outfile 输出文件路径，如果为NULL，则返回ggplot对象
#' @param  x_col 用哪一列作为x轴
#' @param  y_col 用哪一列作为x轴
#' @param  sample_col 时序数据，需要使用这一个参数指定样本ID列
#' @param  facet.by 特征列，会基于facet.by列构建分组面板
#' @param  x_order 基于什么进行重设顺序，字符型向量，例如   c("Base", "Two_Weeks", "Two_Months")
#' @param  xlab x轴标签
#' @param  ylab y轴标签
#' @param  width 输出pdf宽度，单位inches
#' @param  height 输出pdf高度，单位inches
#' @returnType
#' @return
#'
#' @author ZGX
line_ggplot <- function(inputData_ggplot=NULL, outfile="test.pdf", x_col=NULL, y_col=NULL, sample_col=NULL, facet.by=NULL, x_order=NULL, xlab=NULL, ylab=NULL, width=7, height=7){
  library(ggplot2)
  # 重设顺序
  if(!is.null(x_order)){
    inputData_ggplot[, x_col] <- factor(as.character(inputData_ggplot[, x_col]), levels=x_order)
  }
  drawExprs <- NA
  if(is.null(sample_col)){
    drawExprs <- paste("ggobj <- ggplot(data=inputData_ggplot, aes(x=", x_col, ", y=", y_col, "))")
  }else{
    drawExprs <- paste("ggobj <- ggplot(data=inputData_ggplot, aes(x=", x_col, ", y=", y_col, ", color=", sample_col, ", group=", sample_col, "))")
  }
  eval(parse(text=drawExprs))
  ggobj <- ggobj + geom_line(size=1, alpha=0.5) + geom_point(size=2, alpha=0.5)
  if(!is.null(facet.by))
    ggobj <- ggobj + facet_wrap(as.formula(paste0("~", facet.by)))
  if(is.null(xlab))
    xlab <- x_col
  if(is.null(ylab))
    ylab <- y_col
  # 添加x和y轴标题
  ggobj <- ggobj + labs(x=xlab, y =ylab) + theme_bw()
  # 输出
  ggsave(filename = outfile, plot=ggobj, width=width, height=height)
}
