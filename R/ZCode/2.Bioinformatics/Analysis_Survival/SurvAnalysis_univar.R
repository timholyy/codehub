#' @TODO 单因素Cox回归并输出KM曲线
#' @param inputArr 输入数据矩阵，至少包含三列，分别指定生存时间，分组依据，患者状态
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
#' @param variable_col 哪一列作为分组依据，必须是因子型的（函数里会通过levels提取分组标签）
#' @param time_col 哪一列作为生存时间
#' @param status_col 哪一列作为患者状态
#' @param force_plot 是否强制输出KM曲线和森林图
#' @param cutoff 统计学显著性阈值，如果pvalue<cutoff，则输出KM曲线
#' @param risk.table 是否输出risk table曲线
#' @param legend_position legend的位置，默认bottom。设置为none不显示legend
#' @param break.time.by 默认NULL。以多少time作为x轴的step，例如设置为break.time.by=500的话，那么，x轴显示的坐标将会是c(0, 500, 1000, 1500, 2000, 2500, 3000)
#' @param conf.int 是否输出置信区间
#' @returnType list
#' @return 结果矩阵(res)，以及KM曲线的对象(plot)
# 如果不显著，且force_plot=FALSE, 返回list中的plot=NA
#
#' @author ZGX
SurvAnalysis_univar <- function(inputArr=NULL, out_prefix=NULL, variable_col=NULL, time_col="OS_Time", status_col="OS_Status", 
  force_plot=TRUE, cutoff=0.05, conf.int=FALSE, risk.table=TRUE, title = 'Survival curve', legend_position="none", break.time.by=NULL, width=7, height=9){
  library(survminer)
  library(survival)
  # 建立回归formula
  formula_univar <- as.formula(paste0("Surv(", time_col, ", ", status_col, ") ~ ", variable_col))
  # formula_univar <- as.formula("Surv(OS_month, OS_Status) ~ Q('ST_CD8+CD45RO+')")
  print(formula_univar)
  # 拟合回归
  survfit_res <- do.call(survfit, args=list(formula=formula_univar, data=inputArr))
  # Note also that, if you prefer the standard survfit() function, you should use the do.call() function in your example:
  # https://github.com/kassambara/survminer/issues/252
  # 获得pvalue 
  surv_pvalue_res <- surv_pvalue(survfit_res, method = "survdiff")
  # method: method to compute survival curves. Default is "survdiff" (or
  #         "log-rank"). Allowed values are one of:

  #           • "survdiff", log-rank;

  #           • "1": log-rank, LR; --> Regular log-rank test, sensitive
  #             to detect late differences.

  #           • "n": Gehan-Breslow (generalized Wilcoxon), GB; -> detect
  #             early differences.

  #           • "sqrtN": Tarone-Ware, TW; --> detect early differences.

  #           • "S1": Peto-Peto's modified survival estimate, PP; -> more
  #             robust than Tharone-Whare or Gehan-Breslow, detect early
  #             differences

  #           • "S2": modified Peto-Peto (by Andersen), mPP

  #           • "FH_p=1_q=1": Fleming-Harrington(p=1, q=1), FH

  #         To specify method, one can use either the weights (e.g.: "1",
  #         "n", "sqrtN", ...), or the full name ("log-rank",
  #         "gehan-breslow", "Peto-Peto", ...), or the acronyme LR, GB,
  #         .... Case insensitive partial match is allowed.
  #         To learn more about the mathematical background behind the
  #         different log-rank weights, read the following blog post on
  #         R-Addict: Comparing (Fancy) Survival Curves with Weighted
  #         Log-rank Tests
  # 计算各组样本量
  group_count <- table(as.character(inputArr[,variable_col]))
  group_count_names <- paste0("Count_", names(group_count))
  group_count <- as.numeric(group_count)
  names(group_count) <- group_count_names
  # 计算各组中位生存时间
  surv_median_res <- surv_median(survfit_res)
  median_time <- surv_median_res[,"median"]
  median_time_name <- sapply(strsplit(surv_median_res[, "strata"], split="="), function(x){x[2]})
  names(median_time) <- paste0("Median_Time_", median_time_name)
  # median_time <- tapply(inputArr[,time_col], inputArr[,variable_col], median, na.rm=TRUE)
  # names(median_time) <- paste0("Median_Time_", names(median_time))
  # 构建返回值向量
  res <- data.frame(Variable=variable_col, p_value=surv_pvalue_res$pval, t(data.frame(c(group_count, median_time))))
  rownames(res) <- NULL
  # 判断是否输出Kaplan-Meier
  if_outplot <- FALSE
  if(!is.na(surv_pvalue_res$pval<cutoff)){
    if_outplot <- force_plot || surv_pvalue_res$pval<cutoff
  }
  # 获得HR
  hazard_ratios_res <- hazard_ratios(inputArr=inputArr, out_prefix=out_prefix, variable_col=variable_col, time_col=time_col, status_col=status_col, forest_plot=if_outplot, width=width, height=height)
  # 判断是否输出Kaplan-Meier
  if(if_outplot){
    outfile <- paste0(out_prefix, ".KM_curve.pdf")
    checkDir(dirname(outfile))
    # 分组标签
    lgd_labels <- levels(inputArr[, variable_col])
    # lgd_labels <- sort(unique(as.character(inputArr[, variable_col])))
    # 分组颜色
    lgd_labels_cols <- getColor_palette(pal_custom=NULL, pal_name="Set1", col_num=length(lgd_labels), pal_set="brewer", outfile=NULL, force=TRUE)
    # 建立生存曲线对象
    surv_ggobj <- ggsurvplot(survfit_res, data=inputArr, pval=TRUE, conf.int=conf.int, palette=lgd_labels_cols, legend.labs=lgd_labels, 
      surv.scale = 'percent', surv.median.line = 'hv',
      title = title, xlab = time_col, ylab = "Survival probability, %",
      legend = legend_position, legend.title = "Groups",
      ggtheme=theme_bw(base_size=18), risk.table=risk.table, break.time.by=break.time.by)
    # 输出图片
    # ggsave(filename=outfile, plot=surv_ggobj, width=width, height=height)
    if(!is.null(out_prefix)){
      pdf(outfile, onefile=FALSE, width=width, height=height)
      print(surv_ggobj)
      dev.off()
    }
    
    return(list(res=res, hazard_ratios_res=hazard_ratios_res, plot=surv_ggobj))
  }else{
    return(list(res=res, hazard_ratios_res=hazard_ratios_res, plot=NA))
  }
}
