#' @@ HR_P_boxplot
#' @param data_m 画图数据框
#' @param x_index x轴映射的列名，需要加引号，改列是字符型,可以是因子型
#' @param y_index y轴映射的列名，需要加引号，改列是数值型 
#' @param fill_index 点颜色的列
#' @param reorder_x 是否根据fill_index为TRUE的个数对x_index所在列排序
#' @returnType 
#' @return 
#' 
#' @author lw

HR_P_boxplot <- function(data_m, x_index, y_index, fill_index, ylim_bottom = -0.5, ylim_top = 5, reorder_x){
  library(ggplot2)
  library(ggthemes)
  
  #将fill_index列做一步转化
  # data_m$fill_color <- "black"
  # data_m$fill_color[which(data_m[, fill_index] == TRUE)] <- "red"
  #是否根据fill_index为TRUE的个数对x_index所在列排序
  if(reorder_x){
    x_level <- names(rev(sort(tapply(data_m[, fill_index], data_m[,x_index], sum))))
    data_m[,x_index] <- factor(data_m[,x_index], levels = x_level)
     
  }
  # p <- ggplot(data_m, aes(x = data_m[,x_index], y = data_m[,y_index])) + 
  #   geom_point(shape=21, fill = data_m$fill_color, color = data_m$fill_color) + 
  p <- ggplot(data_m, aes(x = data_m[,x_index], y = data_m[,y_index], fill = data_m[,fill_index], color = data_m[,fill_index])) + 
    geom_point(shape=21) + 
    #geom_boxplot(alpha = 0.3) + 
    geom_hline(yintercept = 1) +
    theme_bw() +
    theme(axis.title.x = element_text(face="bold", size=15), 
          axis.text.x = element_text(angle = 30, hjust = 1, size=15),  
          axis.title.y = element_text(face="bold", size=15), 
          axis.text.y  = element_text(size=15), legend.text = element_text(size = 15)) +
    ylim(ylim_bottom, ylim_top)
  return(p)
}
