#' @TODO 计算分布的偏态性
#' @param  input  输入数值型向量
#' @returnType  data.frame
#' @return  返回是否是正态分布
# > test_normality(my_data$len)
#   Shapiro_pvalue Normality   Skewness
# 1      0.1091005      TRUE -0.1425376
#' @author  ZGX
# 
test_normality <- function(input=NULL){
  # 计算偏态系数
  library(e1071)
  skewness_score <- skewness(input, na.rm=TRUE)
  # There are several methods for normality test such as Kolmogorov-Smirnov (K-S) normality test and Shapiro-Wilk’s test.
  # The null hypothesis of these tests is that “sample distribution is normal”. If the test is significant, the distribution is non-normal.
  # Shapiro-Wilk’s method is widely recommended for normality test and it provides better power than K-S. It is based on the correlation between the data and the corresponding normal scores.
  # Note that, normality test is sensitive to sample size. Small samples most often pass normality tests. Therefore, it’s important to combine visual inspection and significance test in order to take the right decision.
  # 利用shapiro test检验正态性
  shapiro_pvalue <- shapiro.test(na.omit(input))$p.value
  res <- data.frame(Normality=c(shapiro_pvalue>0.05), Shapiro_pvalue=shapiro_pvalue, Skewness=skewness_score)
  # ks_pvalue <- ks.test(input)
  # How to determine which distribution fits my data best?
  # Automatic distribution fitting with GAMLSS
  # https://stats.stackexchange.com/questions/132652/how-to-determine-which-distribution-fits-my-data-best
  return(res)
}

# If skewness is less than -1 or greater than 1, the distribution is highly skewed.
# If skewness is between -1 and -0.5 or between 0.5 and 1, the distribution is moderately skewed.
# If skewness is between -0.5 and 0.5, the distribution is approximately symmetric.
# https://help.gooddata.com/doc/en/reporting-and-dashboards/maql-analytical-query-language/maql-expression-reference/aggregation-functions/statistical-functions/predictive-statistical-use-cases/normality-testing-skewness-and-kurtosis



