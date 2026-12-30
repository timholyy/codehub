#' @TODO 根据一个连续型向量对样本分类
#' @param input 输入数据，建议将患者ID作为行名
# > head(input)
#               PDL1 donor_vital_status donor_survival_time
# DO22835 -0.2722257                  0                  NA
# DO22836  0.6092322                  0                  NA
# DO22837  0.0125224                  1                 581
# DO22838 -0.4175010                  1                 695
# DO22839 -0.2456166                  0                  NA
# DO22842 -0.3228046                  1                1423
#' @param var_cols 哪一列作为分组依据
#' @param time 哪一列作为样本生存事件对应的时间
#' @param event 哪一列代表样本生存事件对应的结局，例如0 = alive，1 = dead
#' @param labels 输出标签
#' @param minprop 每组最少的人数（比例）。maxstat=TRUE时有效
#' @param maxstat 是否使用基于“最大选择”策略的分割方法(survminer::surv_cutpoint这种)
#' @param quantile_cutoff 基于百分位数的分割方法，0.5为median。maxstat=FALSE时有效
#' @returnType list
#' @return 包含生存数据和离散型分组，共三列。行名与input相同
#' @author ZGX
#
separatePatient <- function(input=NULL, var_cols=NULL, time="time", event="event", labels=c("Low", "High"), minprop=0.1, maxstat=FALSE, quantile_cutoff=0.5){
  if(maxstat){
    library(survminer)
    res.cut <- surv_cutpoint(data=input, time=time, event=event, variables=var_cols, minprop=minprop, progressbar = TRUE)
    res.cat <- surv_categorize(res.cut, labels=labels)
    res.cat[, var_cols] <- factor(as.character(res.cat[, var_cols]), levels=labels)
    # 2. Plot cutpoint for DEPDC1
    # palette = "npg" (nature publishing group), see ?ggpubr::ggpar
    # plot(res.cut, "DEPDC1", palette = "npg")
    # 3. Categorize variables
    return(list(Categorize_Arr=res.cat, Cutpoint=res.cut))
  }
  if(!maxstat && !is.null(quantile_cutoff)){
    # 构建分组向量，与样本量等长
    group_label <- rep(labels[1], dim(input)[1])
    # 基于百分位数，构建分割点
    cutpoint <- quantile(input[, var_cols], probs=quantile_cutoff)
    if(length(labels)==2){
      # 大于分割点的为labels[2]
      group_label[which(input[, var_cols]>cutpoint)] <- labels[2]
    }
    if(length(labels)==3){
      # 大于分割点[1]的为labels[2]
      group_label[which(input[, var_cols]>cutpoint[1])] <- labels[2]
      # 大于分割点[2]的为labels[3]
      group_label[which(input[, var_cols]>cutpoint[2])] <- labels[3]
    }
    # 构建返回矩阵
    res.cat <- data.frame(input[, c(time, event)], group_label=group_label, check.names=FALSE)
    colnames(res.cat)[3] <- var_cols
    res.cat[, var_cols] <- factor(as.character(res.cat[, var_cols]), levels=labels)
    return(list(Categorize_Arr=res.cat, Cutpoint=cutpoint))
  }
}



# labels