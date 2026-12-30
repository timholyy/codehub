#' @@ 提取回归结果的95%CI以及OR值，可用于meta分析画森林图
#' @param  glm_CI_result 为一串数值，一般是回归结果中的95%CI值，
#' 例子："0.7253 (0.3156-1.5618)"，如果不是这种形式用此函数会报错
#' 能够识别4e-04这样的数据，但是只能是lower_or
#' 对于upper_or能够识别Inf，但转换时被赋值为100
#' @returnType vector
#' @return 
#' 
#' @author 邓春玉
Extract_CI_OR_glm<-function(glm_CI_result){
  ##将字符串拆分
  #univ_OR<-glm_result_1$`univ OR (95% CI for OR)`
  mean_or<-NA
  lower_or<-NA
    upper_or<-NA
    ##判断是否为空字符
    na_num<-grepRaw("[NA]",glm_CI_result)
    if(length(na_num) ==0){

  if(!is.na(glm_CI_result)){
    
    a<-grepRaw("[(]",glm_CI_result)
    #grepRaw("[e-]",glm_CI_result)
    b<-grepRaw("[-]",glm_CI_result,all=TRUE)
    if(length(a) !=0 ){
      
    if(length(b)==2){
      b<-grepRaw("[-]",glm_CI_result,all=TRUE)[2]
    }
    
    c<-grepRaw("[)]",glm_CI_result)
    #提取均值
    mean_or<-as.numeric(substring(glm_CI_result,1,a-1))
    #提取效应值下置信区间
    lower_or<-as.numeric(substring(glm_CI_result,a+1,b-1))
    #提取效应值上置信区间
    upper_or<-substring(glm_CI_result,b+1,c-1)
    if(upper_or=="Inf"){
      upper_or<-100
    }else{
      upper_or<-as.numeric(upper_or)
    }
    
    }
  }
    }
 
  return(c(mean_or=mean_or,lower_or=lower_or,upper_or=upper_or))
}