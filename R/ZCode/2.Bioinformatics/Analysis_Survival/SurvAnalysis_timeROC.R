#' @TODO 生存分析(多元cox)
#' @param inputData 输入数据矩阵，包含生存数据(Time, Status),以及分组指标
# 患者状态(Status)临床随访信息
# PFS: CENSORED=0, PROGRESSION=1
# OS: DECEASED=1, LIVING=0
# > head(inputData)
#   Patient OS_months OS_status risk_score_mean diameter.cm. tumor_multiplicity
# 1     P_1 0.5666667         1        2.126639          2.5                  1
# 2     P_2 0.6333333         1        1.646983          9.0                  1
# 3     P_3 0.6333333         1        1.831078          9.0                  1
# 4     P_4 0.6666667         1        2.231136          4.0                  1
# 5     P_5 0.6666667         1        2.559142          9.0                  0
# 6     P_6 0.7000000         1        2.828232          7.3                  0

#' @param outfile 输出文件路径
#' @param variables 基于什么对样本分组
# 注,因为这个时间依赖的ROC经常会涉及比较,因此variables指定的指标将会分别绘制一条曲线,用于比较这些指标的预后效能
#' @param cutoff 基于什么阈值将样本划分，用于SeSpPPVNPV_obj计算
#' @param time Cox回归用的Time列
#' @param status Cox回归用的Status列
#' @param weighting 使用什么方法计算权重
# ‘weighting="marginal"’ uses the Kaplan-Meier estimator of the censoring distribution.
# ‘weighting="cox"’ model the censoring by the Cox model
# ‘weighting="aalen"’ model the censoring by the additive Aalen model.
#' @param time_points 计算哪些时间点的AUC
# 注意，每一个时间点要有足够多的样本，否则会报这个莫名其妙的错误：
# Error in Mat_data_cont1[, c("T", "marker")] : 
#   incorrect number of dimensions
# 举个例子来说，一套数据在计算的时候设定了time_points=c(6,12,18, 24)，但是该数据中OS_time>=24的患者只有1个，那么此时就会出现这个错误
#
# 确认到是这个原因还是花费了一些时间的，为了能够查到，在这里记录该错误案例：
# 该错误案例来源于：
# ~/Documents/Projects/RCodes/Projects/Project-Temp/LiverSurv_ML_CH/5.timeROC_risk_score.R
#
# 好奇怪，如果 time_points=c(6, 12, 18， 24)就会出错
# 首先看时间，发现三个数据里面都有生存时间大于24的患者，
# > sapply(merged_data_list, function(x){
# +     summary(x[, "OS_months"])
# + })
#         Discovery_Cohort Validation_Cohort_1 Validation_Cohort_2
# Min.           0.1333333            0.200000           0.5666667
# 1st Qu.        6.4833333            7.058333           5.7333333
# Median        12.4166667           12.250000          19.3000000
# Mean          11.0083578           10.995833          17.7357143
# 3rd Qu.       15.5750000           15.441667          30.0666667
# Max.          28.6333333           25.166667          34.7000000
# 但是进一步观察，发现前两个数据中，生存时间大于24的患者只有1个
# 因此，这就是为什么Validation_Cohort_2是可以支持time_points=c(6, 12, 18， 24)，而前两个数据只能支持time_points=c(6, 12, 18)
# 
# > sapply(merged_data_list, function(x){
# +     sum(x[, "OS_months"]>=24)
# + })
#    Discovery_Cohort Validation_Cohort_1 Validation_Cohort_2 
#                   1                   1                  37 
#
# 
#' @param conf_int 是否绘制AUC的置信区间
#' @param iid 必须设置为TRUE才能绘制置信区间
#' @returnType list
#' @return 
#
#' @author ZGX
SurvAnalysis_timeROC <- function(inputData=NULL, outfile=NULL, variables=NULL, cutoff=0, time="Time", status="Status", weighting=c("marginal", "cox", "aalen"), time_points=c(6,12,18), conf_int=TRUE, iid=TRUE){
  library(survival)
  library(survivalROC) 
  library(timeROC)
  # 计算time-dependent ROC
  time_ROC_list <- list()
  measure_list <- list()
  for(test_col in variables){
    # 计算timeROC对象
    timeROC_obj <- timeROC(T=inputData[,time], delta=inputData[,status], marker=inputData[, test_col], cause=1, weighting=weighting[1], times=time_points, iid=iid)
    # 计算各种模型指标
    SeSpPPVNPV_obj <- SeSpPPVNPV(cutpoint=cutoff, T=inputData[,time], delta=inputData[,status], marker=inputData[, test_col], cause=1, weighting=weighting[1], times=time_points, iid=iid)
    # 计算AUC
    measure_res <- data.frame(AUC=timeROC_obj$AUC, (confint(timeROC_obj)$CI_AUC)/100)
    colnames(measure_res) <- c("AUC", "CI_025", "CI_975")
    measure_res <- data.frame(measure_res, sensitivity=SeSpPPVNPV_obj$TP, specificity=1-SeSpPPVNPV_obj$FP)
    measure_list[[test_col]] <- measure_res
    time_ROC_list[[test_col]] <- timeROC_obj
    # time_ROC_list[[test_col]] <- timeROC(T=inputData[,time], delta=inputData[,status], marker=inputData[, test_col], cause=1, weighting=weighting[1], times=time_points, iid=iid)
  }
  names(measure_list) <- names(time_ROC_list) <- variables
  # 设置颜色
  set_color <- getColor_palette(pal_name="Set1", col_num=length(time_ROC_list), pal_set="brewer", outfile=NULL, force=TRUE, print_info=FALSE)
  # 输出
  # 多个指标比较
  if(length(time_ROC_list)>1){
    pdf(outfile)
    plotAUCcurve(time_ROC_list[[1]], conf.int=conf_int, col=set_color[1])
    for(i in 2:length(time_ROC_list)){
      plotAUCcurve(time_ROC_list[[i]], conf.int=conf_int, col=set_color[i], add=TRUE)
    }
    # 图例
    legend("topright", legend=variables, col=set_color[1:length(time_ROC_list)], lty=1, lwd=1)
    dev.off()
  }else{
    # 展示一个指标time-dependent ROC
    pdf(outfile)
    plotAUCcurve(time_ROC_list[[1]], conf.int=conf_int, col=set_color[1])
    # 图例
    legend("topright", legend=variables, col=set_color[1], lty=1, lwd=1)
    dev.off()
  }
  return(measure_list)
}


#   ##-------------Without competing risks-------------------
#      library(survival)
#      data(pbc)
#      head(pbc)
#      pbc<-pbc[!is.na(pbc$trt),] # select only randomised subjects
#      pbc$status<-as.numeric(pbc$status==2) # create event indicator: 1 for death, 0 for censored
     
#      # we evaluate bilirubin as a prognostic biomarker. 
#      ROC.bili<-timeROC(T=pbc$time,
#                        delta=pbc$status,marker=pbc$bili,
#                        cause=1,weighting="marginal",
#                        times=quantile(pbc$time,probs=seq(0.2,0.8,0.1)),
#                        iid=TRUE)
     
#      # we evaluate albumin as a prognostic biomarker.
#      ROC.albumin<-timeROC(T=pbc$time,
#                        delta=pbc$status,marker=-pbc$albumin,
#                        cause=1,weighting="marginal",
#                        times=quantile(pbc$time,probs=seq(0.2,0.8,0.1)),
#                        iid=TRUE)
     
# ROC.risk <- timeROC(T=mydata$OS_months,delta=mydata$OS_status,marker=mydata$risk_score,cause=1,weighting="marginal",times=quantile(mydata$OS_months,probs=seq(0.2,0.8,0.1)), iid=TRUE)
# ROC.diameter <- timeROC(T=mydata$OS_months,delta=mydata$OS_status,marker=mydata$diameter.cm.,cause=1,weighting="marginal",times=quantile(mydata$OS_months,probs=seq(0.2,0.8,0.1)), iid=TRUE)
# compare(ROC.risk,ROC.diameter ) 
#      # we compare albumin and bilirubin as prognostic biomarkers.
#      ROC.albumin #print results for albumin
#      ROC.bili    #print results for bilirubin
#      compare(ROC.albumin,ROC.bili) #compute p-values of comparison tests
#      compare(ROC.albumin,ROC.bili,adjusted=TRUE)
     
#      ##-------------With competing risks-------------------
     
#      data(Melano)
#      head(Melano)
