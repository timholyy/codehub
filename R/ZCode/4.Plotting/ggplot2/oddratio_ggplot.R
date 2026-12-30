#' @TODO 利用ggplot输出oddratio dotplot
#' @param  inputArr 输入矩阵
# > head(inputArr)
#            boxOdds  boxCILow boxCIHigh
# object_1 2.2318900 0.7543566 6.6034180
# object_2 1.3157370 1.0160000 1.7039020
# object_3 1.2286600 0.9674772 1.5603530
# object_4 0.8197413 0.6463458 1.0396540
# object_5 0.9802449 0.9643047 0.9964486
# object_6 0.9786673 0.8649220 1.1073710
# 要求必须有行名，第一列为oddratio，第二列为CI low，第三列为CI high
#' @param  outfile 输出文件路径，需要给出扩展名，例如 test.pdf
#' @param  dot_color dot color
#' @param  xbreaks_length x轴坐标间隔(一共多少个标记点)
#' @param  width 输出pdf的宽
#' @param  height 输出pdf的高
#' @returnType
#' @return
#'
#' @author ZGX
#
oddratio_ggplot <- function(inputArr=NULL, outfile=NULL, dot_color="orange", xbreaks_length=5, xlim_range=NULL, sort=TRUE, width=7, height=7){
  library(ggplot2)
  if(sort){
    inputArr <- inputArr[order(inputArr[,1], decreasing=TRUE), ]
  }
  # 设定y轴标签
  boxLabels <- rownames(inputArr)
  # 设定y轴坐标，注意需要逆向映射
  yAxis  <- dim(inputArr)[1]:1
  df <- data.frame(Variable=yAxis, inputArr, check.names=FALSE)
  # 构建dotplot对象 -- 绘制dot
  drawExprs <- paste0("ggobj <- ggplot(df, aes(x=", colnames(df)[2], ", y=Variable))")
  eval(parse(text=drawExprs))
  # 构建dotplot对象 -- 绘制error bar
  # p <- ggplot(df, aes(x = boxOdds, y = yAxis))
  # 在x=1处添加垂线
  ggobj <- ggobj + geom_vline(aes(xintercept=1), size=0.15, linetype="dashed", color = 'gray50')
  drawExprs <- paste0("ggobj <- ggobj + geom_errorbarh(aes(xmax=", colnames(df)[4], ", xmin=", colnames(df)[3], "), size=0.25, height=0.2, color = 'gray50')")
  eval(parse(text=drawExprs))
  # 调整主题
  ggobj <- ggobj + geom_point(size=1, color=dot_color) + theme_bw() + theme(panel.grid.minor = element_blank())
  # 设置坐标轴标签
  data_range <- range(inputArr)
  # 设定x轴步长
  xbreaks <- NA
  if(is.null(xlim_range)){
    xbreaks <- round(seq(floor(data_range[1]), ceiling(data_range[2]), length=xbreaks_length))
  }else{
    range_floor <- min(floor(data_range[1]), xlim_range[1])
    range_ceiling <- max(ceiling(data_range[2]), xlim_range[2])
    xbreaks <- round(seq(range_floor, range_ceiling, length=xbreaks_length))
  }
   
  # if(!is.null(xbreaks_step)){
  #   xbreaks <- round(seq(floor(data_range[1]), ceiling(data_range[2]), by=xbreaks_step))
  # }
  ggobj <- ggobj + scale_y_continuous(breaks=yAxis, labels=boxLabels) + scale_x_continuous(breaks=xbreaks)
  if(!is.null(xlim_range))
    ggobj <- ggobj + xlim(xlim_range)
  # 输出
  checkDir(dirname(outfile))
  ggsave(filename=outfile, plot=ggobj, width=width, height=height)
}


# library(forestplot)
# setwd("C:\\Users\\wu.xueying\\Desktop")
# rs_forest <- read.csv('rs_forest.csv',header = FALSE)

# forestplot(labeltext = as.matrix(rs_forest[,1:3]),
#            #用数据的前三列作为文本，在图中展示
#            mean = rs_forest$V4, #设置均值
#            lower = rs_forest$V5, #设置均值的lowlimits限
#            upper = rs_forest$V6, #设置均值的uplimits限
#            is.summary = c(T,T,T,F,F,T,F,F,T,F,F),
#            #该参数接受一个逻辑向量，用于定义数据中的每一行是否是汇总值，若是，则在对应位置设置为TRUE，若否，则设置为FALSE；设置为TRUE的行则以粗体出现
#            zero = 1, #设置参照值，此处我们展示的是OR值，故参照值是1，而不是0
#            boxsize = 0.4, #设置点估计的方形大小
#            lineheight = unit(10,'mm'),#设置图形中的行距
#            colgap = unit(3,'mm'),#设置图形中的列间距
#            lwd.zero = 2,#设置参考线的粗细
#            lwd.ci = 1.5,#设置区间估计线的粗细
#            col=fpColors(box='#458B00', summary= "#8B008B",lines = 'black',zero = '#7AC5CD'),
#            #使用fpColors()函数定义图形元素的颜色，从左至右分别对应点估计方形，汇总值，区间估计线，参考线
#            xlab="The estimates",#设置x轴标签
#            graph.pos = 3)#设置森林图的位置，此处设置为3，则出现在第三列