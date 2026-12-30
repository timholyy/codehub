### 比较不同应答情况下预测子分布
#函数continuous_compare_predictor
#' @discription 比较应答与非应答样本间连续型预测子的分布，其中检验方法为wilcox秩和检验
#' @param  predictor predictor 单个连续型变量
#' @param  response 离散型变量，可以为数值型和字符串型，不局限于二值型。（如：0为非应答，1为应答；CR，PR，SD，PD；response，non-response，long-survival）
#' @returnType vector list 
#' @return wilcox秩和检验P值
#' @author zhujiali
continuous_compare_predictor<-function(predictor,
                                       response)
{
  #构建response的因子型变量，用于绘图
  character_response<-as.factor(response)
  #进行wilcox秩和检验，若为多组则两两进行比较
  uni_response<-unique(response)
  result<-matrix(,length(uni_response)-1,length(uni_response)-1)
  colnames(result)<-uni_response[-length(uni_response)]
  row.names(result)<-uni_response[-1]
  na_index<-which(is.na(uni_response)==TRUE)
  for(i in 1:(length(uni_response)-1))
  {
    for(j in (i+1):length(uni_response))
    {
	  if(length(na_index)==0)
	  {
	    p.value<-round(wilcox.test(predictor[which(response==uni_response[i])],
	                             predictor[which(response==uni_response[j])],
								 alternative="two.sided")$p.value,4)
		result[j-1,i]<-p.value						 
	  }
	  else
	  {
	  if(i !=na_index & j !=na_index)
      p.value<-round(wilcox.test(predictor[which(response==uni_response[i])],
	                             predictor[which(response==uni_response[j])],
								 alternative="two.sided")$p.value,4)
	  if(i ==na_index)
	  p.value<-round(wilcox.test(predictor[which(is.na(response)==TRUE)],
	                             predictor[which(response==uni_response[j])],
	     						 alternative="two.sided")$p.value,4)
	  if(j ==na_index)
	  p.value<-round(wilcox.test(predictor[which(response==uni_response[i])],
	                             predictor[which(is.na(response)==TRUE)],
	     						 alternative="two.sided")$p.value,4)							 
	  result[j-1,i]<-p.value
	  }
    }
  }
  return(result)
}