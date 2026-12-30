#' @TODO 构建多因素Cox回归模型结果并绘制列线图(Nomogram)
#' 列线图（Alignment Diagram），又称诺莫图（Nomogram图），它是建立在多因素回归分析的基础上，
#' 将多个预测指标进行整合，然后采用带有刻度的线段，按照一定的比例绘制在同一平面上，从而用以表达预测模型中各个变量之间的相互关系。
#' 因此，logistic，Cox模型结果均可以绘制列线图
#' @param input  输入数据矩阵，各列为生存时间，存活状态以及临床变量的数据框
# > head(input)
#   inst time status age sex ph.ecog ph.karno pat.karno meal.cal wt.loss
# 1    3  306      2  74   1       1       90       100     1175      NA
# 2    3  455      2  68   1       0       90        90     1225      15
# 3    3 1010      1  56   1       0       90        90       NA      15
# 4    5  210      2  57   1       1       90        60     1150      11
# 5    1  883      2  60   1       0      100        90       NA       0
# 6   12 1022      1  74   1       1       50        80      513       0
#' @param time_col  生存时间的列名
#' @param status_col 生存事件对应的列名
#' @param var_cols 变量列的列名  
#' @param endpoints 时间节点，可选任意整数构成的向量，例如 c(1,2,5)，表示时间节点为一年，两年和五年生存率。需要根据实际数据选择，否则可能会报错
#' @param median_survival_time TRUE/FALSE, 表示是否展示中为生存时间的线段
#' @param save_dir  存储结果图的文件名
#' @param width 结果图的宽度，默认为12，这个建议设宽一点，否则数字会重
#' 调整线段刻度数值显示的方法参见  https://zhuanlan.zhihu.com/p/162825472
#' @returnType NULL
#' @return NULL
#' 
#' @author XLW
###############################
multiVar_nomogram <- function(input = NULL, time_col = NULL, status_col = NULL, var_cols = NULL, 
                              endpoints = c(0.5, 1, 2), median_survival_time = TRUE, save_dir = "", width = 12){
  library(rms)  ##绘制列线图
  library(survival)  ##生存分析包
  
  ###（1）关键步骤：按照nomogram要求“打包”数据，可以输入??datadist查看详细说明
  # dd = datadist(input)
  # options(datadist = "dd")
  
  ###（2）构建多元Cox回归模型
  multiv_formula <- as.formula(paste0("Surv(", time_col, ", ", status_col, ")~", paste(var_cols, collapse="+")))
  # 构建多元回归模型
  multiv_model <- cph(multiv_formula, data = input, surv = TRUE, x = TRUE, y = TRUE)
  
  ###（3）绘制诺莫图
  ## 按照选择的enspoints构建函数列表，算出不同时间节点生存率值，显示在列线图上
  surv <- Survival(multiv_model) # 构建生存概率函数
  fun_list <- lapply(endpoints, function(i){
    function(x){surv(365 * i, x)}
  })
  
  ##按照选择的enspoints构建label向量
  fun_label <- paste0(endpoints, "-year Survival Probability")
  
  ###如果包含中位生存时间，在函数列表和label向量分别添加
  if(median_survival_time){
    med <- Quantile(multiv_model) # 计算中位生存时间
    fun_list <- c(fun_list, list(function(x) med(lp=x)))
    fun_label <- c(fun_label, "Median Survival Time")
  }
  ###绘制诺莫图
  nom <- nomogram(multiv_model, fun = fun_list, funlabel = fun_label)
  
  pdf(file = save_dir, width = width)
  plot(nom)
  dev.off()
}

# #test
# library(rms)  ##绘制列线图
# library(survival)  ##生存分析包
# data(lung)
# #不知道为什么把这两个放在函数里就不行，必须得在外面设置好，运行函数才不会有问题
# dd <- datadist(lung) #设置工作环境变量，将数据整合
# options(datadist = 'dd') #设置工作环境变量，将数据整合

# # head(lung)
# # inst time status age sex ph.ecog ph.karno pat.karno meal.cal wt.loss
# # 1    3  306      2  74   1       1       90       100     1175      NA
# # 2    3  455      2  68   1       0       90        90     1225      15
# # # 3    3 1010      1  56   1       0       90        90       NA      15
# multiVar_nomogram(input = lung, time_col = "time", status_col = "status", var_cols = c("age", "sex", "ph.ecog", "ph.karno", "pat.karno"), 
#                               endpoints = c(1,2), median_survival_time = TRUE, save_dir = "nomogram.pdf")