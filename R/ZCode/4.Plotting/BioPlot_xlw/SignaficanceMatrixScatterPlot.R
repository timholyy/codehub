#' @@ SignaficanceMatrixScatterPlot
#' 表现显著性构成的矩阵，行为不同data_set，列为不同的signature，点的大小表示显著（01值控制，也可以通过连续型数值控制此时不表示显著性与否），
#' 可以加入颜色、形状、透明度对应额外属性
#' @param  data_m 数据内容，data.frame类型，包含
#' @param  x_index 字符串，data_m的某一列列名
#' @param  y_index 字符串，data_m的某一列列名
#' @param  size_index 字符串(必设)，data_m的某一列列名，映射气泡的大小
#' @param  shape_index 字符串，data_m的某一列列名，映射气泡形状，默认为NULL（shape = 20）
#' @param  color_index 字符串(必设)，data_m的某一列列名，映射气泡颜色（fill=NULL时）或者映射气泡边框（fill != NULL时）
#' @param  fill_index  字符串，data_m的某一列列名，映射气泡填充颜色，字符型离散变量
#' @param  alpha_index 字符串，data_m的某一列列名，映射气泡透明度，字符型离散变量，默认为NULL（alpha = 1）
#' @param  x_text_angle x轴各个标度是否倾斜显示
#' @param Theme c("classic","gdocs","few") 
#' @param xlab/ylab 自定义xy轴标签名，如果为NULL则认为标签为x_index，y_index
#' @param title 标题
#' @returnType 
#' @return 
#' 
#' @author 
SignaficanceMatrixScatterPlot <- function(data_m, x_index = "", y_index = "", 
                                          size_index = "", color_index = "", shape_index = NULL, fill_index = NULL, alpha_index = NULL,
                                          x_text_angle = TRUE, title = "", xlab = NULL, ylab = NULL, Theme = "gdocs"){
  # 1.基础必设参数
  p1 <- ggplot(data_m, aes(x = data_m[, x_index], y = data_m[, y_index], 
                           size = data_m[, size_index], color = data_m[,color_index]))  
   # + scale_fill_manual(name = color_index, breaks = c("positive", "negative"),values = c("#FA9F98", "#48C4F5"))##气泡颜色，如果填充的映射为"positive", "negative"，那么颜色为红蓝
  
  # 2.主题类型
  library(ggthemes)
  if(Theme == "classic"){
    p2 <- theme_classic()##无网格主图
  }else if(Theme == "gdocs"){
    p2 <- theme_gdocs()##清晰线主题
  }else if(Theme == "few"){
    p2 <- theme_few()##清晰线主题
  }
  p <- p1 + p2
  
  # 3.额外附加参数
  ## shape和alpha参数为一个固定值和一列值时geom_point调用格式不同，因此需要判断
  if(is.null(fill_index)){fill_index <- color_index}
  if(is.null(shape_index) & is.null(alpha_index)){
    p <- p + geom_point(shape = 20, alpha = 0.8, aes(fill = data_m[, fill_index])) 
  }
  if(!is.null(shape_index) & !is.null(alpha_index)){
    p <- p + geom_point(aes(shape = data_m[, shape_index], alpha = data_m[, alpha_index], fill = data_m[, fill_index])) 
  }
  if(is.null(shape_index) & !is.null(alpha_index)){
    p <- p + geom_point(shape = 20, aes(alpha = data_m[, alpha_index], fill = data_m[, fill_index])) 
  }else{
    p <- p + geom_point(alpha = 0.8, aes(shape = data_m[, shape_index], fill = data_m[, fill_index])) 
  }
  
  # 气泡填充颜色
  # p_bubble<-p1+p2+p4+p6
  # if(all(unique(data_m[,fill_index]) %in% c(0,1))==T){
  #   p_bubble<- p_bubble+scale_fill_manual(name=fill_index,breaks = c("0", "1"),values=c("#FA9F98","#48C4F5"))##气泡填充颜色，如果填充的映射为0，1，那么颜色为红蓝
  # }
  
  # 3.是否倾斜x轴标签
  if(x_text_angle){
    p <- p + theme(axis.text.x = element_text(angle = 45, hjust = 1))##坐标轴倾斜
  }
  
  ##判断是否改变xy轴标签
  if(is.null(xlab)){
    xlab <- x_index
  }
  if(is.null(ylab)){
    ylab <- y_index
  }
  p <- p + labs(x = xlab, y = ylab, title = title)
  
  #是否去掉所有图例
  # if(!legend){
  #   p_bubble<-p_bubble+ theme(legend.position = "none")
  # }
  
  return(p)
}