#' @TODO 利用ggplot2输出点阵图（连续型点图)
#' @param input 输入矩阵
# > head(input)
#         cancer_type    gene      logFC    adj.P.Val
# SLC35B2        BLCA SLC35B2  0.9855320 1.154027e-07
# ADAT2          BLCA   ADAT2  0.9644613 2.364176e-05
# ENTPD1         BLCA  ENTPD1 -0.9577485 2.771770e-05
# ENPP1          BLCA   ENPP1 -1.8379859 3.579849e-04
# AMPD2          BLCA   AMPD2  0.5898837 1.056458e-03
# TFB2M          BLCA   TFB2M  0.6277908 2.317376e-03
#' @param outfile 输出文件路径
#' @param x_col x轴对应的列名
#' @param y_col y轴对应的列名
#' @param color_col 使用哪一列作为点的颜色。数值型
#' @param pval_col 使用哪一列作为画图Ｐ值。
# 当前版本将直接基于pval<0.05,将本列离散化，从而使得输出的图中，点的size只有两种
#' @param title 输出图片的标题
#' @param color_space 点阵的颜色范围
# 如果都大于零则设置color_space=c("white", "red")。如果正负都有则设置color_space=c("blue", "white", "red")
# 其中，color_space前面的颜色对应color_col中较小的值
#' @param color_mid 如果color_space的长度为3，请指定中间颜色对应的数值大小，默认为0
#' @param order 是否排序，基于层次聚类-欧式距离
#' @param black_mark 显著的点是否添加黑色外框
#' @param point_shape　点的形状（可选择＂circle"(圆),"rect"（方形），默认为rect）
#' @param width 画板的宽度，默认为７
#' @param height 画板的高度，默认为７
#' @returnType ggplot2 object
#' @return ggplot2 object
#'
#' @author ZGX
#
dot_matrix_ggplot2 <- function(input = NULL, outfile = NULL, 
  x_col = NULL, y_col = NULL, color_col = NULL, pval_col = NULL, title = NULL, 
  color_space = c("blue", "white", "red"), color_mid = 0, order = TRUE, black_mark = FALSE,
  point_shape = "rect", better_theme=TRUE, width = 7, height = 7){
  # 导入依赖package
  library(ggplot2)
  library(reshape2)
  library(dplyr)
  library(tidyr)

  # 设定点阵的形状
  if(point_shape=="rect"){
    point_shape <- 15
  }else{
    point_shape <- 16
  }
  # 将pval离散化为二元变量，显著和不显著
  pval_bin <- input[, pval_col]
  pval_bin[which(input[, pval_col]<0.05)] <- 0
  pval_bin[which(input[, pval_col]>=0.05)] <- 1
  input[, "pval"] <- pval_bin
  # 是否基于相关性排序 -- 层次聚类 - 欧式距离
  if(order){
    # 基于color_col列和color_mid值，构建排序分组
    order_group <- rep("greater", dim(input)[1])
    order_group[which(input[, color_col]<=color_mid)] <- "less"
    input <- data.frame(input, order_group=order_group)
    #　定义排序数据列，对y和x轴进行排序
    y_order_table_tmp = table(input[, "order_group"], input[,y_col]) %>% data.frame()
    x_order_table_tmp = table(input[, "order_group"], input[,x_col]) %>% data.frame()
    y_order_table = dcast(y_order_table_tmp, Var2~Var1, value.var = "Freq")
    x_order_table = dcast(x_order_table_tmp, Var2~Var1, value.var = "Freq")
    colnames(y_order_table)[1] <- "y_axis"
    colnames(x_order_table)[1] <- "x_axis"
    # 排序y轴
    y_order_table$index <- y_order_table[, "greater"] - y_order_table[, "less"]
    y_order_table <- y_order_table[order(y_order_table$index, decreasing = TRUE), ]
    # 排序x轴
    x_order_table$index <- x_order_table[, "greater"] - x_order_table[, "less"]
    x_order_table <- x_order_table[order(x_order_table$index, decreasing = TRUE), ]
    #　将y_axis,x_axis强制转化为因子，方便排序
    # y_order_table$y_axis <- factor(y_order_table$y_axis, levels = y_order_table$y_axis)
    # x_order_table$x_axis <- factor(x_order_table$x_axis, levels = x_order_table$x_axis)
    # print("==================================================================================")
    # print(x_order_table$x_axis)
    # print("==================================================================================")
    # # 数据格式转换
    # input_conv <- as.data.frame(pivot_wider(data=input, id_cols=x_col, names_from = y_col, values_from = color_col))
    # rownames(input_conv) <- input_conv[, x_col]
    # input_conv <- input_conv[, unique(as.character(input[, y_col])), drop=FALSE]
    # # 基于层次聚类进行排序 (这种方法并不太符合需求，因为数值的大小会改变排序，而实际上我们只需要“分类”的排序)
    # hclust_xcol <- hclust(dist(input_conv, method = "euclidean"), method = "complete")
    # hclust_ycol <- hclust(dist(t(input_conv), method = "euclidean"), method = "complete")
    # order_xcol <- rownames(input_conv)[hclust_xcol$order]
    # order_ycol <- colnames(input_conv)[hclust_ycol$order]
    order_xcol <- as.character(x_order_table$x_axis)
    order_ycol <- as.character(y_order_table$y_axis)
    input[, x_col] <- factor(as.character(input[, x_col]), levels=order_xcol)
    input[, y_col] <- factor(as.character(input[, y_col]), levels=order_ycol)
  }
  # 构建ggplot2对象
  drawExprs <- paste0("ggobj <- ggplot(input, aes(x=", x_col, ", y=", y_col, ")) + geom_point(aes(color=", color_col, ", size=", pval_col, "), shape=", point_shape, ")")
  # 执行表达式
  eval(parse(text=drawExprs))
  # 设定点阵颜色
  if(length(color_space)==3){
   drawExprs <- paste0('ggobj <- ggobj + scale_colour_gradient2(low = "', color_space[1], '", mid = "', color_space[2], '", high = "', color_space[3], '", midpoint = ', color_mid, ', space = "Lab", na.value = "grey50")')
  }else{
   ggobj <- ggobj + scale_colour_gradient(low = "blue", high = "red", space = "Lab", na.value = "grey50")
  }
  # 执行表达式
  eval(parse(text=drawExprs))
  # 设定点阵大小
  ggobj <- ggobj + scale_size(limit=c(0,1), range=c(7,2), breaks = c(0,1), labels=c("pval<0.05", "pval>=0.05"), name="pval")
  # 是否需要在显著外面加黑框
  if(black_mark){
    drawExprs <- paste0("ggobj <- ggobj + geom_point(data = input[input[,'pval'] %in% 0,],aes(x=", x_col, ", y=", y_col, ",size=", pval_col, "), shape= point_shape-15 ,color = 'black',alpha=1.2)")
    eval(parse(text=drawExprs))
  }
  # https://stackoverflow.com/questions/15965870/fill-and-border-colour-in-geom-point-scale-colour-manual-in-ggplot
  # ggplot(df, aes(own, method)) + 
  #     geom_point(aes(colour=factor(label), 
  #     fill = factor(label)), shape=21, size = 4) + 
  #     scale_fill_manual(values=c("blue", "cyan4")) + 
  #     scale_colour_manual(values=c("white", "black"))
  # 设定主题
  ggobj <- ggobj + theme_light()
  ggobj <- ggobj + theme(axis.text.x=element_text(angle=90, vjust=0.5, hjust=1))
  # 设定标题
  ggobj <- ggobj + labs(title = title)

  if(better_theme){
    ggobj <- ggobj + theme(panel.background=element_rect(colour="black",fill="white"),
      panel.grid=element_line(colour="grey",linetype="dashed"),
      panel.grid.major=element_line(colour="grey",linetype="dashed",size=0.2),
      axis.title=element_blank(),
      axis.text.y=element_text(size=11, colour = "black"),
      axis.text.x=element_text(size=10, colour = "black", angle=90, hjust=1, vjust=0.5),
      axis.ticks=element_line(color="black"),
      legend.text=element_text(size=9),legend.position = "bottom",
      legend.title=element_text(size=10),legend.direction = "horizontal",
      legend.key = element_rect(fill="white",colour = "black"))
  }
  # 输出
  print("output figure")
  pdf(file=outfile, width =width, height=height)
  print(ggobj)
  dev.off()
  # ggsave(filename=outfile, plot = ggobj, width =width, height=height)
  # 返回结果
  return(ggobj)
}

