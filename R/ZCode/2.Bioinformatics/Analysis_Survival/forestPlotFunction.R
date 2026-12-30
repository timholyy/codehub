####################################################################################
# 整体功能简介：
# 对函数Cox.function返回的结果量身定做一个后续函数，用于绘制森林图
###################################################################################
# 重要使用函数简介
#（1）forestPlotFunction：根据Cox.function函数返回的表格形式结果，包括：单多因素的HR（95% CI for HR）和 p
#（2）需要source一个去除离群值的函数~/CodeLib/3.DataScience/Outlier/getOutlierIdx.R
###################################################################################
# 创建作者: lw
# 日期：2020/1/22
###################################################################################
# ref: https://www.rdocumentation.org/packages/forestplot/versions/1.9/topics/forestplot
# example: https://cran.r-project.org/web/packages/forestplot/vignettes/forestplot.html
###################################################################################
# 修改日志
###################################################################################
# 1) 日期：              修改者：
#    简要修改内容：
# 
# 
###################################################################################
# 2) 日期：               修改者：
#    简要修改内容：
# 
# 
###################################################################################

###################################################################################
#函数名称：forestPlotFunction
#' @description 对临床变量的单多因素COX分析结果，画森林图展示
#' @param Coxfunction_result  dataframe，Cox.function返回结果
#' @param out_prefix 输出文件路径前缀
#' @param HR_rank 是否按HR从小到大排列变量，默认为TRUE
#' @param width pdf宽度
#' @param height pdf高度
#' @return NULL
forestPlotFunction <- function(Coxfunction_result=NULL, out_prefix, HR_rank = TRUE, width = 12, height = 10)
{
  pdf(file = paste0(out_prefix, "_forestPlot.pdf"), width = width, height = height)

  ####给定一个variate，HR (95% CI for HR), p value构成的3列数据框，获得森林图对象
  customForestPlot <- function(HR_df, HR_rank = HR_rank){
    library(forestplot)
    
    #1. 提取HR，95% CI lower，upper 构成的3列数据框, 第一行留空，与左边显示的table中列名相同高度
    CI <- gsub("\\(|\\)", "", unlist(strsplit(HR_df[,2], split = " "))[seq(2, dim(Coxfunction_result)[1]*2, 2)]) # 提取所有()中的区间
    interval <- data.frame(
        mean  = as.numeric(unlist(strsplit(HR_df[,2], split = " "))[seq(1, dim(Coxfunction_result)[1]*2, 2)]),  #HR 值
        lower = as.numeric(unlist(strsplit(CI, split = "-"))[seq(1, dim(Coxfunction_result)[1]*2, 2)]), #95% CI lower
        upper = as.numeric(unlist(strsplit(CI, split = "-"))[seq(2, dim(Coxfunction_result)[1]*2, 2)])) #95% CI upper
   
    #2.重新排序
    if(HR_rank){
      #按照HR从小到大排列行
      HR_df <- HR_df[order(interval$mean, decreasing = FALSE),]
      interval <- interval[order(interval$mean, decreasing = FALSE),]
    }
    
    #3. 判定CI显示时的区间，避免离群值以及Inf的干扰
    #排除区间中的Inf和NA
    lower <- as.numeric(gsub(-Inf, max(interval$lower, na.rm = TRUE), interval$lower))
    lower <- na.omit(lower)
    upper <-as.numeric(gsub(Inf, min(interval$upper, na.rm = TRUE), interval$upper))
    upper <- na.omit(upper)
    #排除区间中的离群值
    lowerIdx <- handle_outlier(input=lower)$lowerIdx
    if(length(lowerIdx) > 0){lower <- lower[-lowerIdx]}
    upperIdx <- handle_outlier(input=upper)$upperIdx
    if(length(upperIdx) > 0){upper <- upper[-upperIdx]}
    
    #4.左半部分显示的table
    display_table <- rbind(colnames(HR_df), HR_df)
    interval <- rbind(NA, interval)
    
    #5. 森林图对象
    fp <- forestplot(labeltext = as.matrix(display_table), 
                     mean = interval$mean, lower = interval$lower, upper = interval$upper,
                     is.summary = c(TRUE, rep(FALSE, nrow(display_table)-1)), #第一行字体加粗
                     clip=c(min(c(lower, 0)), max(upper, 1)),  #设定CI 显示时2的区间
                     xlog=FALSE, 
                     zero = 1,
                     boxsize = 0.4, #设置点估计的方形大小
                     lineheight = unit(10,'mm'),#设置图形中的行距
                     new_page = TRUE,
                     colgap = unit(3,'mm'),#设置图形中的列间距
                     lwd.zero = 2,#设置参考线的粗细
                     lwd.ci = 1.5,#设置区间估计线的粗细
                     col=fpColors(box='#458B00', summary= "#8B008B",lines = 'black',zero = '#7AC5CD'))
                     #使用fpColors()函数定义图形元素的颜色，从左至右分别对应点估计方形，汇总值，区间估计线，参考线

  }
  
  #单因素结果森林图
  HR_df <- Coxfunction_result[,c(1,3,4)]
  customForestPlot(HR_df, HR_rank)
  #多因素结果森林图
  HR_df <- Coxfunction_result[,c(1,5,6)]
  customForestPlot(HR_df, HR_rank)
  dev.off()
}


