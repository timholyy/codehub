#' @TODO 可视化单多因素COX分析(cox_regression.R)的结果
#' @param HR_df  输入数据矩阵
# > head(HR_df)
#                        Object     HR HR_CI_025 HR_CI_975       pvalue
# CD4.Naive           CD4.Naive 0.7778    0.6750    0.8964 0.0005166808
# Th.cell               Th.cell 0.8457    0.7168    0.9979 0.0471246372
# pDC                       pDC 0.9213    0.7699    1.1024 0.3705691009
# B.cells               B.cells 1.0135    0.8562    1.1997 0.8759391738
# Monocytes.CD14 Monocytes.CD14 1.0157    0.8622    1.1964 0.8524071002
# CD8.Effector     CD8.Effector 1.1176    0.9641    1.2955 0.1401858473
#                            HR (95% CI)
# CD4.Naive       0.7778 (0.675, 0.8964)
# Th.cell        0.8457 (0.7168, 0.9979)
# pDC            0.9213 (0.7699, 1.1024)
# B.cells        1.0135 (0.8562, 1.1997)
# Monocytes.CD14 1.0157 (0.8622, 1.1964)
# CD8.Effector   1.1176 (0.9641, 1.2955)
#
#' @param outfile  输出文件
#' @returnType list
#' @return list中分别包含单元和多元cox的结果
#' @author ZGX
#
cox_table_plot <- function(HR_df=NULL, outfile=NULL, zero_value=1, auto_col=TRUE, width = 12, height = 7){
  library(forestplot)
  # 去除HR为NA的变量
  HR_df <- HR_df[which(!is.na(HR_df[, 2])), ]
  # 基于HR排序
  HR_df <- HR_df[order(HR_df[, 2], decreasing = FALSE),]
  # 替换掉INF值
  sub_inf <- function(x, sub_method=max){
    sub_value <- sub_method(x[which(is.finite(x))], na.rm=TRUE)
    inf_idx <- which(is.infinite(x))
    if(length(inf_idx)>0)
      x[inf_idx] <- sub_value
    return(x)
  }
  # 判定CI显示时的区间，避免离群值以及Inf的干扰
  HR_df[, 3] <- sub_inf(as.numeric(HR_df[, 3]), sub_method=min)
  HR_df[, 4] <- sub_inf(as.numeric(HR_df[, 4]), sub_method=max)
  
  # pvalue取四位有效数字
  HR_df[, 5] <- round(HR_df[, 5], digits=4)
  # 设定森林图表格，添加标题行
  HR_df_table <- as.matrix(HR_df[,c(1, 6, 5)])
  HR_df_table <- rbind(colnames(HR_df_table), HR_df_table)
  # 设定森林图数值矩阵（添加一行NA，以对应标题行）
  HR_df2 <- rbind(NA, HR_df[, c(2:4)])
  HR_df2 <- data.frame(HR_df2, box_col='orange')
  if(auto_col){
    box_col <- as.character(HR_df2[, "box_col"])
    box_col[which(HR_df2[, "HR"]<1)] <- "blue"
  }
  # 设定森林图边界
  clip_tmp_min <- min(c(0, HR_df2[, 2]), na.rm=TRUE)
  clip_tmp_max <- max(c(2, HR_df2[, 3]), na.rm=TRUE)
  
  clip_tmp <- c(clip_tmp_min, clip_tmp_max)
  # clip_tmp <- c(-Inf, Inf)
  pdf(outfile, onefile=FALSE, width = width, height = height)
  # 构建森林图对象
  forestplot_obj <- forestplot(labeltext = HR_df_table, 
    mean = as.numeric(HR_df2[, 1]), lower = as.numeric(HR_df2[, 2]), upper = as.numeric(HR_df2[, 3]),
    is.summary = c(TRUE, rep(FALSE, nrow(HR_df2)-1)), # 第一行字体加粗
    align=c("l", "c", "c"),
    clip=clip_tmp,  # 设定CI 显示时2的区间
    xlog=FALSE, 
    zero = zero_value,
    boxsize = 0.2, # 设置点估计的方形大小
    # xticks=c(0,1,seq(1, 2, length=3)), 
    # lineheight = unit(10,'mm'), # 设置图形中的行距
    new_page = TRUE,
    txt_gp =fpTxtGp(ticks=gpar(cex=0.8)), # x轴字体
    # colgap = unit(3,'mm'),# 设置图形中的列间距
    lwd.zero = 1,# 设置参考线的粗细
    lwd.ci = 1,# 设置区间估计线的粗细
    col=fpColors(box=as.character(HR_df2[,"box_col"]), summary= "#8B008B",lines = 'gray50',zero = '#7AC5CD'))
    #使用fpColors()函数定义图形元素的颜色，从左至右分别对应点估计方形，汇总值，区间估计线，参考线
  dev.off()
}

# cox_table_plot <- function(HR_df=NULL, outfile=NULL, width = 12, height = 7){
#   library(forestplot)
#   # 去除HR为NA的变量
#   HR_df <- HR_df[which(!is.na(HR_df[,"HR"])), ]
#   # 基于HR排序
#   HR_df <- HR_df[order(HR_df$HR, decreasing = FALSE),]
#   # 替换掉INF值
#   sub_inf <- function(x, sub_method=max){
#     sub_value <- sub_method(x[which(is.finite(x))], na.rm=TRUE)
#     inf_idx <- which(is.infinite(x))
#     if(length(inf_idx)>0)
#       x[inf_idx] <- sub_value
#     return(x)
#   }
#   # 判定CI显示时的区间，避免离群值以及Inf的干扰
#   HR_df$HR_CI_025 <- sub_inf(as.numeric(HR_df$HR_CI_025), sub_method=min)
#   HR_df$HR_CI_975 <- sub_inf(as.numeric(HR_df$HR_CI_975), sub_method=max)
  
#   # pvalue取四位有效数字
#   HR_df[, "pvalue"] <- round(HR_df[, "pvalue"], digits=4)
#   # 设定森林图表格，添加标题行
#   HR_df_table <- as.matrix(HR_df[,c("Object", "HR (95% CI)", "pvalue")])
#   HR_df_table <- rbind(colnames(HR_df_table), HR_df_table)
#   # 设定森林图数值矩阵（添加一行NA，以对应标题行）
#   HR_df2 <- rbind(NA, HR_df[, c("HR", "HR_CI_025", "HR_CI_975")])
  
#   # 设定森林图边界
#   clip_tmp_min <- min(c(0, HR_df2$HR_CI_025), na.rm=TRUE)
#   clip_tmp_max <- max(c(2, HR_df2$HR_CI_975), na.rm=TRUE)
  
#   clip_tmp <- c(clip_tmp_min, clip_tmp_max)
#   # clip_tmp <- c(-Inf, Inf)
#   pdf(outfile, onefile=FALSE, width = width, height = height)
#   # 构建森林图对象
#   forestplot_obj <- forestplot(labeltext = HR_df_table, 
#     mean = as.numeric(HR_df2$HR), lower = as.numeric(HR_df2$HR_CI_025), upper = as.numeric(HR_df2$HR_CI_975),
#     is.summary = c(TRUE, rep(FALSE, nrow(HR_df2)-1)), # 第一行字体加粗
#     align=c("l", "c", "c"),
#     clip=clip_tmp,  # 设定CI 显示时2的区间
#     xlog=FALSE, 
#     zero = 1,
#     boxsize = 0.3, # 设置点估计的方形大小
#     # xticks=c(0,1,seq(1, 2, length=3)), 
#     # lineheight = unit(10,'mm'), # 设置图形中的行距
#     new_page = TRUE,
#     txt_gp =fpTxtGp(ticks=gpar(cex=0.8)), # x轴字体
#     # colgap = unit(3,'mm'),# 设置图形中的列间距
#     lwd.zero = 2,# 设置参考线的粗细
#     lwd.ci = 1.5,# 设置区间估计线的粗细
#     col=fpColors(box='#458B00', summary= "#8B008B",lines = 'black',zero = '#7AC5CD'))
#     #使用fpColors()函数定义图形元素的颜色，从左至右分别对应点估计方形，汇总值，区间估计线，参考线
#   dev.off()
# }

