#' @TODO 单因素Cox回归计算HR
#' @param inputArr 输入数据矩阵，至少包含三列，分别指定生存时间，自变量，患者状态
# 患者状态(OS_Status)临床随访信息
# PFS: CENSORED=0, PROGRESSION=1
# OS: DECEASED=1, LIVING=0
# 注意，variable_col那一列的factor level是有讲究的
# 在计算HR的时候，将以levels中的第一个作为reference
# > head(inputArr)
#         TMB    SEX OS_Time OS_Status AGE_GROUP  DRUG_TYPE TMB_Group
# 2  3.345731   Male       4         0     31-50 PD-1/PDL-1     TMB_L
# 3  1.115244   Male       3         1     61-70 PD-1/PDL-1     TMB_L
# 4  3.345731 Female      17         1     50-60      Combo     TMB_L
# 6  6.691462   Male       8         1     50-60      Combo     TMB_L
# 9  3.345731 Female       1         1       <30 PD-1/PDL-1     TMB_L
# 14 1.115244   Male      17         0       >71 PD-1/PDL-1     TMB_L
#' @param out_prefix 输出森林图文件路径前缀
#' @param variable_col 哪一列作为COX回归的自变量
#' @param time_col 哪一列作为生存时间
#' @param status_col 哪一列作为患者状态
#' @param forest_plot 是否输出森林图
#' @returnType data.frame
#' @return 结果矩阵(res)，包含HR, HR %95 CI, pvalue
# Briefly, an HR > 1 indicates an increased risk of death (according to the definition of h(t)) if a specific condition is met by a patient.
# An HR < 1, on the other hand, indicates a decreased risk.
#
# 针对HR无限大的结果进行解释:
# 有时会看到得到的结果中HR是无限大的，可能的原因是：其中一个分组中没有“事件”发生（status都是0）。那么此时Wald test是无效的，而likelihood ratio and score tests仍然有效

# 针对不同的pvalue进行解释:
# coxph一共返回三种方法的检验结果，包括likelihood-ratio test, Wald test, and score logrank statistics。
# 这三种方法近乎等价的，在充足的样本的情况下，会给出类似的结果；而对小样本时likelihood-ratio test比其他方法都要好。因此一般我们使用Likelihood ratio test (res$logtest)。


# 
#' @author ZGX
#
hazard_ratios <- function(inputArr=NULL, out_prefix=NULL, variable_col=NULL, time_col="OS_Time", status_col="OS_Status", forest_plot=FALSE, width=7, height=7){
  library(survminer)
  library(survival)
  # 建立回归formula
  formula_used <- NA
  if(length(variable_col)>1){
    formula_used <- as.formula(paste0("Surv(", time_col, ", ", status_col, ") ~ ", paste(variable_col, collapse="+")))
  }else{
    formula_used <- as.formula(paste0("Surv(", time_col, ", ", status_col, ") ~ ", variable_col))
  }
  print(formula_used)
  # 构建cox模型
  coxph_fit_res <- coxph(formula=formula_used, data=inputArr)
  # 对于Cox回归模型的假设检验通常采用似然比检验，Wald检验和记分检验，其检验统计量均服从卡方分布，其自由度为模型中待检验的自变量个数
  # 通过summary(coxph_fit_res)可提取coxph的结果
  # 输出结果中有三种不同的检验，包括Likelihood ratio test (res$logtest), Score (logrank) test (res$sctest), Wald test (res$waldtest)
  # 绘制森林图
  if(forest_plot && !is.null(out_prefix)){
    outfile <- paste0(out_prefix, ".forest_plot.pdf")
    checkDir(dirname(outfile))
    print("Output file is")
    print(outfile)
    ggforest_obj <- ggforest(coxph_fit_res, data = inputArr)
    ggsave(filename=outfile, plot=ggforest_obj, width=width, height=height)
  }
  # 提取Hazard_Ratios
  HR <- exp(coxph_fit_res$coefficients)
  HR_CI <- exp(confint(coxph_fit_res))
  res <- data.frame(Object=rownames(HR_CI), HR=HR, HR_CI, logrank_pvalue=summary(coxph_fit_res)$sctest["pvalue"], wald_pvalue=summary(coxph_fit_res)$waldtest["pvalue"], Likelihood_pvalue=summary(coxph_fit_res)$logtest["pvalue"])
  colnames(res)[3:4] <- c("HR_CI_025", "HR_CI_975")
  return(res)
}


