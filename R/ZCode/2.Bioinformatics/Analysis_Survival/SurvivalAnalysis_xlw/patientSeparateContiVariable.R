# Date:  Wed Nov 07 20:23:37 2018 ------------------------------
# Function: patientSeparateContiVariable
# 根据一个连续型向量对样本分类，返回的数据框里加上一列label
# 
###################################################################
#' @@ patientSeparateContiVariable
#' @param  x 一个数据框，至少包含两列，一列patient，一列value
#' @param  contiVariable_col 连续型特征值在第几列
#' @param  quantile_threshold 可选为"median", "mean", "quartile"取上25%，或者用一个数值设定自定义阈值比如20%, 默认为median
#' @param  value_threshold 根据先验知识已经知道一个确定的数值用作阈值，默认为NULL
#' @param  class_num 只针对于自定义阈值，设定分类的数目，可选2，3，默认为2
#' @param  medianAs 表示取值等于中值的样本归到Top组，Bottom组还是样本数较少的一组
#' @returnType data.frame
#' @return 
#' 
#' @author lw
patientSeparateContiVariable <- function(x, contiVariable_col, quantile_threshold = "median", value_threshold = NULL, class_num,
                                         medianAs = c("Top","Bottom","Smallcohort")){
  # 1.set the threshold value
  value <- x[, contiVariable_col]
  # 1.1 如果没有给定一个具体数值作为阈值
  threshold_value <- value_threshold
  if(is.null(threshold_value)){
    #分成两类的情况
    threshold_value <- switch(EXPR = quantile_threshold, median = median(value), mean = mean(value), 
                              quartile = quantile(value)[4]) #75%
    #用自定义阈值分为两类的情况
    if(class_num == 2 & is.null(threshold_value)){
      threshold_value <- quantile(value, probs = quantile_threshold)#自行设定分位数 
    }
    #分为三类的情况
    if(class_num == 3){
      threshold_value_up <- quantile(value, probs = 1-quantile_threshold) #top 
      threshold_value_down <- quantile(value, probs = quantile_threshold) #bottom
    }
  }
  
  
  # 2.set sample label for patients 
   ##(1) if only one threshold value
  if(class_num == 2){ 
    x[, 'label'] <- NA
    x[which(x[, contiVariable_col] > threshold_value), 'label'] <- "Top"
    x[which(x[, contiVariable_col] < threshold_value), 'label'] <- "Bottom"
    if(medianAs == "Bottom"){ #
      x[which(x[, contiVariable_col] == threshold_value), 'label'] <- "Bottom"
    }else if(medianAs == "Top"){
      x[which(x[, contiVariable_col] == threshold_value), 'label'] <- "Top"
    }else{
      label <- sort(table(x[, 'label']))
      if(length(label) == 1){ #表示所有取值均大于等于中值或小于等于中值，不存在另外一组
        x[which(x[, contiVariable_col] == threshold_value), 'label'] <- setdiff(c("Top", "Bottom"), names(label)[1])
      }else{
        x[which(x[, contiVariable_col] == threshold_value), 'label'] <- names(label)[1]
      } 
      
    }
    
  }else{ 
    ##(2) if only two threshold value
    x[, 'label'] <- "Other"
    x[which(x[, contiVariable_col] > threshold_value_up), 'label'] <- "Top"
    x[which(x[, contiVariable_col] < threshold_value_down), 'label'] <- "Bottom"
  }
  x[which(is.na(x[, contiVariable_col])), 'label'] <- NA  #如果该样本没有取值，那么标签为NA
  x[,'label'] <- as.factor(x[,'label'])
  return(x)
}

#test
# testData <- data.frame(sample = sample(LETTERS, 100, replace = TRUE), Num = 1:100)
# patientSeparateContiVariable(x=testData, contiVariable_col=2, quantile_threshold = "median", value_threshold = NULL, class_num=2)
# patientSeparateContiVariable(x=testData, contiVariable_col=2, quantile_threshold = "median", value_threshold = 30, class_num=2)
