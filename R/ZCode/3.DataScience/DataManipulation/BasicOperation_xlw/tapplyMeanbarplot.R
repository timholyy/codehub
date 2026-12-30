#' @@ tapplyMeanbarplot
#' 在给定数据集中分别计算每个variable 的均值和方差，然后根据均值排秩画bar图，颜色对应variable的类别

#' @param  value_dataframe 长数据，至少有三列，一列value，一列variable，一列dataSet(列名就是dataSet)，可参照PDAUC结构
#' load("/pub6/temp/immunophenoscore/predictors_evaluation_result/2.ResponseMarkers_Correlation&Prediction/2.PredictEffect/2.AUC/PDAUC.RData")
#' @param  value_index 需要求均值的列列名（value_dataframe某一列）
#' @param  variable_index variable列名（value_dataframe某一列）
#' @param  select_data 选定某些数据集
#' @param  select_variable 选定某些variable
#' @param  variable_Basic_infor x轴各个变量的信息矩阵，主要需要给出这些变量的分类信息，以便给bar上色
#' @param  variable_index_infor variable_Basic_infor中变量名所在列列名
#' @param  variable_class_index variable_Basic_infor中变量类别所在列列名
#' @returnType list
#' @return [[1]]画图数据框, [[2]]ggplot 绘图对象p1
#' 
#' @author 
tapplyMeanbarplot <- function(value_dataframe, value_index, variable_index, select_data, select_variable, 
                              variable_Basic_infor, variable_index_infor, variable_class_index){
  #1.限定数据集和变量
  value_dataframe <- value_dataframe[which(value_dataframe$dataSet %in% select_data),]
  value_dataframe <- value_dataframe[which(value_dataframe[,variable_index] %in% select_variable),]
  #2.计算均值
  value_mean <- tapply(value_dataframe[,value_index], value_dataframe[,variable_index], function(x){mean(na.omit(x))})
  value_sd <- tapply(value_dataframe[,value_index], value_dataframe[,variable_index], function(x){sd(na.omit(x))})
  #3.给变量均值向量附上变量类别
  variable_Basic_infor$value_mean <- value_mean[as.character(variable_Basic_infor[,variable_index_infor])]
  variable_Basic_infor$value_sd <- value_sd[as.character(variable_Basic_infor[,variable_index_infor])]
  #4.排序（原代码 source("/pub6/temp/immunophenoscore/Code/IP/BioPlot/Order_ggplot.R") 后调用 Order_ggplot，
  # 该文件不在库内；这里用等价的基础 R 实现：按 value_mean 降序重排并固定因子水平）
  variable_Basic_infor <- variable_Basic_infor[order(variable_Basic_infor[, "value_mean"], decreasing = TRUE), , drop = FALSE]
  variable_Basic_infor[, variable_index_infor] <- factor(
    variable_Basic_infor[, variable_index_infor],
    levels = unique(variable_Basic_infor[, variable_index_infor])
  )
  
  # return(list(ggplot = p1, plot_dataframe = variable_Basic_infor))
  return(variable_Basic_infor)
}

# p1 <- ggplot(data = variable_Basic_infor, aes(x = variable_index_infor, y = value_mean, 
#                                               fill = variable_Basic_infor[,variable_class_index])) +
#   geom_bar(position = "dodge",stat = "identity") +
#   theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, size=12), axis.text.y = element_text(size=12))