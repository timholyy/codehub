#' @TODO 进行单多因素COX分析
#' @param input  输入数据矩阵
# > head(input)
#   donor_survival_time donor_vital_status submitted_donor_id    B.cells
# 1                 362                  0       TCGA-6D-AA2E -0.6029652
# 2                1120                  0       TCGA-A3-3306  0.5914698
# 3                1436                  0       TCGA-A3-3307 -0.6029652
# 4                  16                  0       TCGA-A3-3308  0.2737130
# 5                1191                  1       TCGA-A3-3311  1.3459963
# 6                 735                  1       TCGA-A3-3313  2.7962773
#     CD4.Naive CD4.Memory CD8.Effector    Th.cell Monocytes.CD14         DC
# 1 -0.17763977 -1.2229446   -1.1181968 -0.9130044      1.5427554 -1.6799152
# 2  0.39047034 -1.2229446   -0.6121410  1.5441248     -0.5265303 -0.3636876
# 3 -0.09863997 -1.0159196   -0.1279237  1.1845880     -0.5265303 -0.0502482
# 4 -0.30935782 -1.2229446   -1.1181968  0.7854758     -0.5265303  0.6851780
# 5 -0.34526011 -0.1232236   -0.2385005 -0.1049964     -0.5265303  0.2790804
# 6 -1.38246771 -1.2229446   -1.1181968  2.1773608     -0.5265303 -1.1298658
#' @param time_col  生存时间的列名
#' @param status_col 生存事件对应的列名
#' @param var_cols 变量列的列名
#' @returnType list
#' @return list中分别包含单元和多元cox的结果
# > lapply(res_list, head)
# $univ_res
#                        Object     HR HR_CI_025 HR_CI_975       pvalue
# B.cells               B.cells 1.0135    0.8562    1.1997 0.8759391738
# CD4.Naive           CD4.Naive 0.7778    0.6750    0.8964 0.0005166808
# CD4.Memory         CD4.Memory 1.2842    1.1094    1.4864 0.0008046575
# CD8.Effector     CD8.Effector 1.1176    0.9641    1.2955 0.1401858473
# Th.cell               Th.cell 0.8457    0.7168    0.9979 0.0471246372
# Monocytes.CD14 Monocytes.CD14 1.0157    0.8622    1.1964 0.8524071002
#                            HR (95% CI)
# B.cells        1.0135 (0.8562, 1.1997)
# CD4.Naive       0.7778 (0.675, 0.8964)
# CD4.Memory     1.2842 (1.1094, 1.4864)
# CD8.Effector   1.1176 (0.9641, 1.2955)
# Th.cell        0.8457 (0.7168, 0.9979)
# Monocytes.CD14 1.0157 (0.8622, 1.1964)

# $multiv_res
#                        Object     HR HR_CI_025 HR_CI_975    pvalue
# B.cells               B.cells 1.2250    0.8663    1.7321 0.2509008
# CD4.Naive           CD4.Naive 1.0520    0.4889    2.2636 0.8967900
# CD4.Memory         CD4.Memory 1.3484    0.7247    2.5085 0.3453755
# CD8.Effector     CD8.Effector 1.1607    0.9357    1.4398 0.1752106
# Th.cell               Th.cell 1.1365    0.5845    2.2100 0.7060786
# Monocytes.CD14 Monocytes.CD14 1.0739    0.8909    1.2945 0.4546512
#                            HR (95% CI)
# B.cells         1.225 (0.8663, 0.4889)
# CD4.Naive       1.052 (0.8663, 0.4889)
# CD4.Memory     1.3484 (0.8663, 0.4889)
# CD8.Effector   1.1607 (0.8663, 0.4889)
# Th.cell        1.1365 (0.8663, 0.4889)
# Monocytes.CD14 1.0739 (0.8663, 0.4889)
#
#' @author ZGX
#
cox_regression <- function(input=NULL, time_col=NULL, status_col=NULL, var_cols=NULL){
  library(survival)
  # ============================================================================================================================================================================
  # 单因素分析
  # ============================================================================================================================================================================
  # 构建单元回归formula
  univ_formulas <- sapply(var_cols, function(x){
    as.formula(paste0("Surv(", time_col, ", ", status_col, ")~", x))
  })
  # 构建单元回归模型
  univ_models <- lapply(univ_formulas, function(formula_used, inputArr=input){
    coxph(formula=formula_used, data=inputArr)
  })
  # 提取结果
  univ_results <- lapply(univ_models, function(coxph_fit_res){
    # 提取Hazard_Ratios
    HR <- round(exp(coxph_fit_res$coefficients), digits = 4)
    HR_CI <- round(exp(confint(coxph_fit_res)), digits = 4)
    # 对于Cox回归模型的假设检验通常采用似然比检验，Wald检验和记分检验，其检验统计量均服从卡方分布，其自由度为模型中待检验的自变量个数
    # 通过summary(coxph_fit_res)可提取coxph的结果
    # 输出结果中有三种不同的检验，包括Likelihood ratio test (res$logtest), Score (logrank) test (res$sctest), Wald test (res$waldtest)
    # pvalues <- lapply(summary(coxph_fit_res)[c("sctest", "waldtest", "logtest")], function(x){
    #   x["pvalue"]
    # })
    pvalues <- summary(coxph_fit_res)$coefficients[,"Pr(>|z|)"]
    # 构建针对HR及其%95CI的描述
    Desc_Str <- paste0(HR, " (", HR_CI[1], ", ", HR_CI[2], ")")
    # 返回矩阵
    res <- data.frame(Object=rownames(HR_CI), HR=HR, HR_CI, pvalue=pvalues, Description=Desc_Str)
    colnames(res) <- c("Object", "HR", "HR_CI_025", "HR_CI_975", "pvalue", "HR (95% CI)")
    return(res)
  })
  # 合并矩阵
  univ.result <- Reduce("rbind", univ_results)

  # ============================================================================================================================================================================
  # 多因素分析
  # ============================================================================================================================================================================
  # 构建多元回归formula
  multiv_formula <- as.formula(paste0("Surv(", time_col, ", ", status_col, ")~", paste(var_cols, collapse="+")))
  # 构建多元回归模型
  multiv_model <- coxph(multiv_formula, data = input)
  # 提取结果
  HR <- round(exp(multiv_model$coefficients), digits = 4)
  HR_CI <- round(exp(confint(multiv_model)), digits = 4)
  pvalues <- summary(multiv_model)$coefficients[,"Pr(>|z|)"]
  Desc_Str <- paste0(HR, " (", HR_CI[1], ", ", HR_CI[2], ")")
  # 整合输出内容为data.frame
  multiv_result <- data.frame(Object=rownames(HR_CI), HR=HR, HR_CI, pvalue=pvalues, Description=Desc_Str)
  colnames(multiv_result) <- c("Object", "HR", "HR_CI_025", "HR_CI_975", "pvalue", "HR (95% CI)")
  res_list <- list(univ_res=univ.result, multiv_res=multiv_result)
  return(res_list)
}