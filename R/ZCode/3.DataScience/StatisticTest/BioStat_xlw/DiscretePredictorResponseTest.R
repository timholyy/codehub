### 离散型预测子比较
#函数名称：discrete_compare 
#' @description 离散型变量与应答变量构建列联表进行相关性检验
#' @param predictor 离散型变量，可以为数值型或者字符串型
#' @param response  应答变量，可以为数值型也可以为离散型的字符型，不要求为二值变量（如：0为非应答，1为应答；CR，PR，SD，PD；response，non-response，long-survival）
#' @returnType list(p_value)
#' @return  返回离散型预测子与应答是否显著关联检验P值
#' @author  zhujiali
discrete_compare<-function(predictor,
                           response)
{
  #构建离散型变量与应答变量的列联表
  uni_predictor<-unique(predictor) 
  uni_response<-unique(response)
  number_matrix<-matrix(0,length(uni_response),length(uni_predictor))
  colnames(number_matrix)<-uni_predictor
  row.names(number_matrix)<-uni_response
  for(i in 1:length(uni_predictor))
  {
    for(j in 1:length(uni_response))
    {
      number_matrix[j,i]<-length(intersect(which(response==uni_response[j]),which(predictor==uni_predictor[i])))
    }
  }
  #构建理论频数矩阵
  theory_matrix<-t(matrix(apply(number_matrix,1,sum),length(uni_response),1)%*%matrix(apply(number_matrix,2,sum),1,length(uni_predictor)))/sum(number_matrix)
  #如果样本总数大于40并且所有项的理论频数都大于等于5，进行不校正的卡方检验
  if(sum(number_matrix)>40 & length(which(theory_matrix<5))==0)
  {
    chisq<-chisq.test(number_matrix,correct=F)
    #result<-(list(matrix=number_matrix,p_value=chisq$p.value))
    result<-list(p_value=chisq$p.value)
  }else if(sum(number_matrix)>40 & length(which(theory_matrix<5))==1 &length(which(theory_matrix<1))==0) {
    #如果样本总数大于40并且有一项的理论频数小于5并且大于等于1，则进行校正的卡方检验
      chisq<-chisq.test(number_matrix,correct=T)
      #result<-(list(matrix=number_matrix,p_value=chisq$p.value))
      result<-list(p_value=chisq$p.value)
    
  }else{
    #不满足上述两种条件的话就进行Fisher检验
    fisher<-fisher.test(number_matrix,simulate.p.value=TRUE)
    #result<-(list(matrix=number_matrix,p_value=fisher$p.value)) 
    result<-fisher$p.value
  }
  
  
  return(result)
}