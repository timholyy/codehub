#' @TODO 利用ggplot输出point plot（离散型点图)
#' @param inputData_ggplot 输入矩阵
# > head(inputData_ggplot)
#    feature       fdr class          bias
# 1  ADORA2A 0.7626187  BLCA  low_BMI_bias
# 2     BTLA 0.7626187  BLCA high_BMI_bias
# 3 C10orf54 0.7626187  BLCA  low_BMI_bias
# 4    CD200 0.4246531  BLCA high_BMI_bias
# 5  CD200R1 0.8604021  BLCA high_BMI_bias
# 6     CD27 0.7626187  BLCA high_BMI_bias
#' @param outfile 输出文件路径 
#' @param pval_col 使用哪一列作为画图Ｐ值 
#' @param x_col x轴对应的列名
#' @param y_col y轴对应的列名
#' @param color_col 基于哪一列划分颜色
#' @param color_space 点的颜色空间，字符型向量，需要给出name
# > color_space
# high_BMI_bias  low_BMI_bias 
#         "red"        "blue" 
#' @param clustering 是否排序，按照两种颜色分别集中在右上（color_space中的第一个颜色）和左下（color_space中的第二个颜色）排序
#' @param sig_theme 描绘无统计学意义的点的方法，默认为"fading"
# "fading"，表示点的颜色深浅根据Ｐ值大小梯度边淡
# "none"，表示删除无统计学意义的点
# "black_mark"，所有点正常描绘，把有统计学意义的点边缘描黑
#' @param point_shape　描绘点的形状（可选择＂circle"(圆),"rect"（方形），默认为圆形）
#' @param legend 是否需要图注，默认为不需要（FALSE为不需要，TRUE为需要，默认FALSE）
#' @param width 画板的宽度，默认为７
#' @param height 画板的高度，默认为７
#' @returnType ggplot object
#' @return 
#'
#' @author ZGＷ

point_disc_ggplot <- function(inputData_ggplot = NULL, outfile = NULL, 
    x_col = NULL, y_col = NULL, pval_col = NULL, color_col = NULL, 
    color_space = NULL, clustering = TRUE, 
    sig_theme = "fading", point_shape = "circle", legend = FALSE, width = 7, height = 7){

    # 测试数据BMI
    #  load("~/Documents/Projects/project_Heyi/BMI/ImmuCheckPoint.RData")
    #  ImmuCheckPoint <- ImmuCheckPoint[,c(1,3,9:10)]
    #  color_choice <- c("red","blue")
    #  names(color_choice) <- c("high_BMI_bias","low_BMI_bias")   
    #  inputData_ggplot = ImmuCheckPoint ; outfile = "~/Documents/test5.pdf" ; 
    #  pval_col = "fdr" ; x_col = "feature" ; y_col = "class" ; color_col = "bias" ;  color_space =  color_choice ;
    #  clustering = TRUE ;legend = FALSE ; sig_theme = "fading" ;
    #  point_shape = "circle" ; width = 8 ; height = 5
    # 导入Ｒ包
    library(ggplot2)
    library(reshape2)
    library(dplyr)
    # =======================================================================================
    # 对数据进行基础操作，添加必需的列，并对这些列的数据类型进行校正
    # =======================================================================================
    # 定义离散Ｐ值的三个区间（p<0.05,0.05<p<=0.2,p>0.2),准备以不同大小的画点
    inputData_ggplot$point_size <- ifelse(inputData_ggplot[, pval_col] <= 0.05 , 7 , ifelse(inputData_ggplot[,pval_col] > 0.1 , 1 , 2))
    # 将color_col列转化为字符，便于后面的颜色区分
    inputData_ggplot[, color_col] <- as.character(inputData_ggplot[, color_col])
    # 设立形状参数圆形shape值为16,方形为15
    if(point_shape == "circle"){
        shape_type <- 16
    }
    if(point_shape == "rect"){
        shape_type <- 15
    }
   
    # =======================================================================================
    # 构建基础ggplot2对象"ggobj"，后续所有设定都是对本ggobj对象进行“添加”
    # =======================================================================================
    # 准备画板，以x_col为x轴，y_col为y轴，画出p<=0.05的点
    drawExprs <- paste0("ggobj <- ggplot(data = inputData_ggplot[inputData_ggplot$point_size == 7, ], aes(y = ", y_col, ", x = ", x_col, "))")
    # 以color_col列区别颜色，形状为填充圆形，大小为５，透明度为0.7画点
    drawExprs <- paste0(drawExprs, " + geom_point(aes(color = ", color_col, ",size = point_size), shape = shape_type, alpha = 0.7)")
    # sig_theme == "none"只画出p<=0.05的点
    if(sig_theme == "none"){
        drawExprs <- paste0(drawExprs, "+ scale_size_continuous(pval_col, breaks = 5, labels = '<=0.05')")
    }    
    # sig_theme == "fading"，表示点的颜色深浅根据Ｐ值大小梯度边淡
    if(sig_theme == "fading"){
        # 画出0.05<p<0.2的点，大小分别为４，透明度为0.6
        drawExprs <- paste0(drawExprs, "+ geom_point(data = inputData_ggplot[inputData_ggplot$point_size == 2, ], aes(y = ", y_col, ", x = ", x_col, ",color = ", color_col, ",size = point_size), shape = shape_type, alpha = 0.6)")
        # 画出p>0.2的点，大小分别为2，透明度为0.3
        drawExprs <- paste0(drawExprs, "+ geom_point(data = inputData_ggplot[inputData_ggplot$point_size == 1, ], aes(y = ", y_col, ", x = ", x_col, ",color = ", color_col, ",size = point_size), shape = shape_type, alpha = 0.3)")
        # 添加点的size映射
        drawExprs <- paste0(drawExprs, "+ scale_size_continuous(pval_col, range = c(1, 7), breaks = c(1, 2, 7), labels = c('>0.1','0.05~0.1','<=0.05'))")
    }

    # 如果参数为＂black_mark"，有统计学意义的点外周描黑
    if(sig_theme == "black_mark"){
        # 为p<=0.05的点添加黑框
        drawExprs <- paste0(drawExprs, "+ geom_point(data = inputData_ggplot[inputData_ggplot$point_size == 7, ], aes(y = ", y_col, ", x = ", x_col, ",size = point_size ) , color = 'black', shape = shape_type-15, alpha = 1.2)")
        # 画出0.05<p<0.2的点
        drawExprs <- paste0(drawExprs, "+ geom_point(data = inputData_ggplot[inputData_ggplot$point_size == 2, ],  aes(y =", y_col, ", x =", x_col, ",color =", color_col, ",size = point_size), shape = shape_type , alpha = 0.7)")
        # 画出p>0.2的点
        drawExprs <- paste0(drawExprs, "+ geom_point(data = inputData_ggplot[inputData_ggplot$point_size == 1, ], aes(y = ", y_col, ", x = ", x_col, ",color = ", color_col, ",size = point_size),shape = shape_type, alpha = 0.7)")
        # 添加点的size映射
        drawExprs <- paste0(drawExprs, "+ scale_size_continuous(pval_col,range = c(1, 7),breaks = c(1, 2, 7),labels = c('>0.1','0.05~0.1','<=0.05'))")
    }
    # 添加点的颜色映射
    drawExprs <- paste0(drawExprs, " + scale_color_manual(values = color_space)")

    # 进行点的排序
    if(clustering){
        # 定义排序数值
        front_value <- names(color_space)[1] 
        back_value <- names(color_space)[2]
        # 针对y轴定义排序数据
        y_order_table_tmp = table(inputData_ggplot[, color_col], inputData_ggplot[, y_col]) %>% data.frame()
        y_order_table = dcast(y_order_table_tmp , Var2~Var1 , value.var = "Freq")
        colnames(y_order_table)[1] <- "y_axis"
        # 对y进行排序
        y_order_table$index <- y_order_table[,front_value] - y_order_table[,back_value]
        y_order_table <- y_order_table[order(y_order_table$index,decreasing = T),]
        y_order_table$y_axis <- factor(y_order_table$y_axis,levels = y_order_table$y_axis)
        # 针对x轴定义排序数据
        x_order_table_tmp = table(inputData_ggplot[, color_col], inputData_ggplot[, x_col]) %>% data.frame()
        x_order_table = dcast(x_order_table_tmp , Var2~Var1 , value.var = "Freq")
        colnames(x_order_table)[1] <- "x_axis"
        # 对x轴进行排序
        x_order_table$index <- x_order_table[,front_value] - x_order_table[,back_value]
        x_order_table <- x_order_table[order(x_order_table$index,decreasing = T),]
        x_order_table$x_axis <- factor(x_order_table$x_axis,levels = x_order_table$x_axis)
        # 添加排序指令
        drawExprs <- paste0(drawExprs, " + scale_y_discrete(limit = rev(y_order_table$y_axis)) + scale_x_discrete(limit = rev(x_order_table$x_axis))")
    }

    # 设定主题
    drawExprs <- paste0(drawExprs, " + theme(panel.background=element_rect(colour='white',fill='white'), axis.title=element_blank(),
        axis.text.x=element_text(size=10,colour = 'black',angle=90,vjust=0.5,hjust=1),axis.text.y=element_text(size=10,colour = 'black'),
        axis.ticks=element_blank(),legend.text=element_text(size=10),axis.line=element_blank())")
    # 设置网格
    drawExprs <- paste0(drawExprs, "+geom_tile(data=inputData_ggplot,aes(y=", y_col, ", x=", x_col, "),fill=NA,color='black')")
    # 去除legend
    if(!legend){
      drawExprs <- paste0(drawExprs, " + theme(legend.position = 'none')")
    }

    # 执行表达式
    eval(parse(text=drawExprs))
    # 检查outfile是否为空，为空返回图片
    if(!is.null(outfile)){
        # checkDir(dirname(outfile))
        pdf(outfile, width=width, height=height)
        print(ggobj)
        dev.off()
    }
    return(ggobj)
}

