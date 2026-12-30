#' @@ heatmapRearrange
#' 热图进行行列重排，以便观察一些现象
#' @param  data_m 存储热图内容的数据框，data.frame类型
#' @param  x_index 字符串，data_m的某一列列名
#' @param  x_sequence 字符组成的向量，自定义绘制热图时行标签显示的顺序，如果为NULL，则不会重排顺序
#' @param  y_index 字符串，data_m的某一列列名
#' @param  y_sequence 字符组成的向量，自定义绘制热图时列标签显示的顺序(注意排第一个的会在图最下面)，如果为NULL，则不会重排顺序
#' @param  fill_index 字符串(必设)，data_m的某一列列名，映射热图颜色，需为数值型
#' @param  is.text T/F 是否在热图色块上面显示数值
#' @param  xlab/ylab 自定义xy轴标签名，如果为NULL则认为标签为x_index，y_index
#' @param  title 标题
#' @param  pdffile 存储pdf文件地址(包括名称) 
#' @param  pdfwidth,pdfheight pdf文件宽和高
#' @return 
#' 
#' @author 
heatmapRearrange <- function(data_m, x_index = "", x_sequence, y_index = "", y_sequence,
                             fill_index = "", is.text, title = "", xlab = NULL, ylab = NULL, pdffile = "", pdfwidth, pdfheight){
  #1.进行行列重排
  if(!is.null(x_sequence)){
    data_m <- data_m[which(data_m[, x_index] %in% x_sequence),]
    data_m[, x_index] <- factor(data_m[, x_index], levels = x_sequence)
  }
  if(!is.null(y_sequence)){
    data_m <- data_m[which(data_m[, y_index] %in% y_sequence),]
    data_m[, y_index] <- factor(data_m[, y_index], levels = y_sequence)
  }
  
  #2.是否在热图色块上面显示数值
  p <- ggplot(data = data_m, aes(x = data_m[, x_index], y = data_m[, y_index], fill = data_m[, fill_index])) + 
    geom_tile(color="white") + 
    scale_fill_gradient(low = "white", high = "blue", limit = c(0.5,1), na.value = "white") +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, size=12), axis.text.y = element_text(size=12))+ 
    labs(x = xlab, y = ylab, title = title)
  
  if(is.text){
    p <- p + geom_text(aes(x = data_m[, x_index], y = data_m[, y_index], label = data_m[, fill_index]), color = "black", size = 5)
  }
  
  pdf(file = pdffile, width = pdfwidth, height = pdfheight)
  print(p)
  dev.off()
  
  return(p)
}
