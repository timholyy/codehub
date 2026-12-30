#' @TODO 利用ggplot输出barplot
#' @param inputData_ggplot 输入矩阵
# > head(inputData_ggplot)
#       dataset   gene cell        corr        pval fill_col    color_col
# 1   GSE117468 ADARB2  aDC -0.16451261 0.008356560      NEG          SIG
# 68  GSE136757 ADARB2  aDC -0.36306674 0.004356389      NEG          SIG
# 135 GSE106992 ADARB2  aDC  0.09959199 0.252246914      POS          NOT
# 202  GSE83582 ADARB2  aDC  0.07508168 0.453253631      POS          NOT
# 269  GSE79704 ADARB2  aDC  0.03471866 0.785347427      POS          NOT
# 336  GSE69967 ADARB2  aDC -0.38497316 0.063221659      NEG          NOT
#' @param outfile 输出文件路径，如果为NULL，则返回ggplot对象
#' @param xcol x轴对应的列名
#' @param ycol y轴对应的列名
#' @param fill_col 指定填充颜色的列，设置为NULL则不填充颜色
#' @param title 标题
#' @param stack_barplot 是否是堆栈barplot
#' @param order 是否基于ycol对xcol降序排列
#' @param scale_fill_manual 指定颜色空间，字符型向量，必须有names
# > scale_fill_manual
#         NEG          NS         POS 
#      "blue" "lightgray"       "red" 
#' @param scale_fill_gradient 是否用连续值设定，指定颜色空间，字符型向量，NULL表示非连续设定
# c("white","red") 
#' @param scale_colour_manual 指定外框颜色，字符型向量，必须有names
# > scale_colour_manual
#         SIG         NOT          
#      "black"     "white"   
#' @param add_text 是否在barplot上添加 bar value的文字
#' @param horizontal 是否是水平barplot
# horizontal参数只改变输出的图像是否水平。无论horizontal是TRUE/FALSE，ycol列总是指代value column
#' @returnType NULL
#' @return
#'
#' @author ZGX
barplot_ggplot <- function(inputData_ggplot=NULL, outfile=NULL, xcol=NULL, ycol=NULL, fill_col=NULL, color_col=NULL,
  scale_fill_manual=NULL, scale_fill_gradient = NULL, mid_value=NULL, scale_colour_manual = NULL,
  title=NULL, stack_barplot=FALSE, order=TRUE,
  add_text=FALSE, horizontal=FALSE, width = 7, height = 7){
  library(grid)
  library(ggplot2)
  # 转换输入数据到ggplot格式
  # inputData_ggplot <- dataframe2ggplot(inputArr, keyCol=keyCol)
  # colnames(inputData_ggplot) <- c(keyCol, "Type", "Value")
  # 更换marker的表述模式
  # markers <- as.character(inputData_ggplot[,"Type"])
  # inputData_ggplot[,"Marker"] <- gsub("_AND_", " & ", gsub(".POS", "+", gsub(".NEG", "-", gsub("", "", markers))))
  if(order){
    # 基于ycol对xcol降序排列
    ordered_xcol <- as.character(inputData_ggplot[, xcol])[order(inputData_ggplot[, ycol], decreasing=TRUE)]
    inputData_ggplot[, xcol] <- factor(as.character(inputData_ggplot[, xcol]), levels=ordered_xcol)
  }
  # 确定x和y轴
  draw_expr <- ""
  draw_expr <- paste0("barplot_ggobj <- ggplot(data=inputData_ggplot, aes(x=", xcol, ", y=", ycol, ", fill=", fill_col, ", color=", color_col, "))")
  # if(!is.null(fill_col)){
  #   draw_expr <- paste0("barplot_ggobj <- ggplot(data=inputData_ggplot, aes(x=", xcol, ", y=", ycol, ", fill=", fill_col, ", color=", color_col, "))")
  # }else{
  #   draw_expr <- paste0("barplot_ggobj <- ggplot(data=inputData_ggplot, aes(x=", xcol, ", y=", ycol, "))")
  # }
  # 执行表达式
  eval(parse(text=draw_expr))

  # 是否使用statck barplot
  if(stack_barplot){
    barplot_ggobj <- barplot_ggobj + geom_bar(stat="identity")
  }else{
    barplot_ggobj <- barplot_ggobj + geom_bar(stat="identity", position=position_dodge())
  }
  # 是否手动设定fill颜色
  if(!is.null(scale_fill_manual))
    barplot_ggobj <- barplot_ggobj + scale_fill_manual(breaks=names(scale_fill_manual), values=scale_fill_manual)
    # 手动设定连续fill颜色
  if(!is.null(scale_fill_gradient)){
    if(is.null(mid_value)){
      barplot_ggobj <- barplot_ggobj + scale_fill_gradient(low =scale_fill_gradient[1], high =scale_fill_gradient[2], space = "Lab", na.value = "grey50")
    }else{
      barplot_ggobj <- barplot_ggobj + scale_fill_gradient2(low =scale_fill_gradient[1], mid = scale_fill_gradient[2], high =scale_fill_gradient[3], midpoint = mid_value, space = "Lab", na.value = "grey50")
    }
  }
    
  # 是否手动设定外框颜色
  if(!is.null(scale_colour_manual))
    barplot_ggobj <- barplot_ggobj + scale_colour_manual(breaks=names(scale_colour_manual), values=scale_colour_manual)

  # 是否添加标题
  if(!is.null(title))
    barplot_ggobj <- barplot_ggobj + labs(title=title)
  
  # 是否添加ycol的值
  if(add_text){
    draw_expr <- paste0('barplot_ggobj <- barplot_ggobj + geom_text(aes(label=', ycol, '), color="black", size=3)')
    # 执行表达式
    eval(parse(text=draw_expr))
  }
  # 是否水平barplot
  if(horizontal){
    barplot_ggobj <- barplot_ggobj + coord_flip()
  }
  # 设定主题 
  barplot_ggobj <- barplot_ggobj + theme_light() +
    theme(axis.text.x = element_text(angle=90, hjust=1, vjust = 0.5))
  if(is.null(outfile)){
    return(barplot_ggobj)
  }else{
    pdf(outfile, width = width, height = height)
    grid.draw(barplot_ggobj)
    dev.off()
  }
}
