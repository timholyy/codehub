#' @TODO 二元Cox回归并输出KM曲线
#' @param inputArr 输入数据矩阵，至少包含四列，分别指定生存时间，分组依据（2列），患者状态
# 患者状态(OS_Status)临床随访信息
# PFS: CENSORED=0, PROGRESSION=1
# OS: DECEASED=1, LIVING=0
# 注意，分组依据那一列的factor level是有讲究的
# 在计算HR的时候，将以levels中的第一个作为reference
# > head(inputArr)
#         TMB    SEX OS_Time OS_Status AGE_GROUP  DRUG_TYPE TMB_Group
# 2  3.345731   Male       4         0     31-50 PD-1/PDL-1     TMB_L
# 3  1.115244   Male       3         1     61-70 PD-1/PDL-1     TMB_L
# 4  3.345731 Female      17         1     50-60      Combo     TMB_L
# 6  6.691462   Male       8         1     50-60      Combo     TMB_L
# 9  3.345731 Female       1         1       <30 PD-1/PDL-1     TMB_L
# 14 1.115244   Male      17         0       >71 PD-1/PDL-1     TMB_L
#' @param out_prefix 输出文件路径前缀
#' @param variable_col 哪两列作为分组依据，这两列数据必须都是离散型的
#' @param time_col 哪一列作为生存时间
#' @param status_col 哪一列作为患者状态
#' @param force_plot 是否强制输出KM曲线和森林图
#' @param cutoff 统计学显著性阈值，如果pvalue<cutoff，则输出KM曲线
#' @param risk.table 是否输出risk table曲线
#' @param conf.int 是否输出置信区间
#' @returnType list
#' @return 结果矩阵(res)，以及KM曲线的对象(plot)
# 如果不显著，且force_plot=FALSE, 返回list中的plot=NA
#
#' @author ZGX
#
# SurvAnalysis_multi <- function(inputArr=NULL, out_prefix=NULL, variable_col=NULL, time_col="OS_Time", status_col="OS_Status", 
#   force_plot=TRUE, cutoff=0.05, conf.int=FALSE, risk.table=TRUE, width=7, height=7){
#   library(survminer)
#   library(survival)
#   # 建立回归formula
#   formula_multi <- as.formula(paste0("Surv(", time_col, ", ", status_col, ") ~ ", paste(variable_col, collapse="+")))
#   print(formula_multi)
#   # 拟合回归
#   survfit_res <- do.call(survfit, args=list(formula=formula_multi, data=inputArr))
#   # Note also that, if you prefer the standard survfit() function, you should use the do.call() function in your example:
#   # https://github.com/kassambara/survminer/issues/252
#   # 获得pvalue 
#   surv_pvalue_res <- surv_pvalue(survfit_res, method = "survdiff")

#   # 构建分组索引
#   group_index <- data.frame(paste(variable_col[1], inputArr[, variable_col[1]], sep="_"), paste(variable_col[2], inputArr[, variable_col[2]], sep="_"))
#   group_index <- apply(group_index, 1, paste, collapse="_")
#   # 计算各组样本量
#   group_count <- table(group_index)
#   names(group_count) <- paste0("Count_", names(group_count))
#   # 统计中位生存时间
#   median_time <- tapply(inputArr[,time_col], group_index, median, na.rm=TRUE)
#   names(median_time) <- paste0("Median_Time_", names(median_time))
#   # 构建返回值矩阵
#   res <- data.frame(Variable=paste(variable_col, collapse="+"), p_value=surv_pvalue_res$pval, t(data.frame(c(group_count, median_time))))
#   rownames(res) <- NULL
#   # 判断是否输出Kaplan-Meier
#   if_outplot <- FALSE
#   if(!is.na(surv_pvalue_res$pval<cutoff)){
#     if_outplot <- force_plot || surv_pvalue_res$pval<cutoff
#   }
#   # 获得HR
#   hazard_ratios_res <- hazard_ratios(inputArr=inputArr, out_prefix=out_prefix, variable_col=variable_col, time_col=time_col, status_col=status_col, forest_plot=if_outplot)
#   # 判断是否输出Kaplan-Meier
#   if(if_outplot){
#     outfile <- paste0(out_prefix, paste(variable_col, collapse="_"), ".pdf")
#     # 分组标签
#
#
# ===================================================================================================================================================================================================================
# 
# 注意， 这一行可能导致输出的图片中的分组颜色不对应
# lgd_labels <- sort(unique(group_index))
#
# ===================================================================================================================================================================================================================
#
#
#
#
#     lgd_labels <- sort(unique(group_index))
#     # 分组颜色
#     lgd_labels_cols <- getColor_palette(pal_custom=NULL, pal_name="Set1", col_num=length(lgd_labels), pal_set="brewer", outfile=NULL, force=TRUE)
#     # 建立生存曲线对象
#     surv_ggobj <- ggsurvplot(survfit_res, data=inputArr, pval=TRUE, conf.int=conf.int, palette=lgd_labels_cols, legend.labs=lgd_labels, 
#       surv.scale = 'percent', surv.median.line = 'hv',
#       title = 'Survival curve', xlab = 'Time', ylab = "Survival probability, %",
#       legend = 'right', legend.title = "Groups",
#       ggtheme=theme_bw(base_size=18), risk.table=risk.table)
#     # 输出图片
#     # ggsave(filename=outfile, plot=surv_ggobj, width=width, height=height)
#     pdf(outfile, onefile=FALSE, width=width, height=height)
#     print(surv_ggobj)
#     dev.off()
#     return(list(res=res, hazard_ratios_res=hazard_ratios_res, plot=surv_ggobj))
#   }else{
#     return(list(res=res, hazard_ratios_res=hazard_ratios_res, plot=NA))
#   }
# }

