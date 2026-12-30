# Date:  Thu May 16 19:47:08 2019 ------------------------------
# Function: 计算一个预测得分的临床客观应答率，进行高低得分的应答率差异检验
# 
# 注意，离散变脸也必须输入一个阈值，或者直接中值作为阈值
###################################################################

#' @@ 应答率计算并进行高低得分的应答率差异检验
#' @param  Score 需要计算客观应答率的得分
#' @param  RECIST 包含“CR”,"PR","SD","PD"的应答标准，和Score的个数一样
#' @param  cutoff 得分score的阈值,一般输入一个数值，如果没有数值输入，则为meidan
#' @returnType 元素
#' @return orr
#' 
#' @author 

ORR_Compute<-function(Score,RECIST,cutoff="median"){
  
  x<-Score
  if(all(c("CR","PR","SD","PD") %in% unique(RECIST)  == c(FALSE ,FALSE, FALSE, FALSE))){
    print("There is no CR and PR here!")
    result<-list(high_orr=NA,low_orr=NA,ORR_p_value=NA,ORR_95CI=NA)
  }else{
    
  ##判断进行计算的样本量，在去掉NA的情况下如果没超过10就不进行计算了。
  if(length(na.omit(x))< 10 | length(na.omit(RECIST))< 10){
    result<-list(high_orr=NA,low_orr=NA,ORR_p_value=NA,ORR_95CI=NA)
  }else{
  ##判断缺失
if("CR" %in% RECIST | "PR" %in% RECIST){
  ORR_index1<-grep("CR",RECIST)
  ORR_index2<-grep("PR",RECIST)
  ORR_index<-na.omit(c(ORR_index1,ORR_index2))
}else {
  ORR_index<-NA
}

##判断是否有缺失的RECIST指标  
if("SD" %in% RECIST | "PD" %in% RECIST){
  
  No_ORR_index1<-grep("SD",RECIST)
  No_ORR_index2<-grep("PD",RECIST)
  No_ORR_index<-na.omit(c(No_ORR_index1,No_ORR_index2))
}else{
  No_ORR_index<-NA
}
    require(gridExtra)
##判断得分是否有特殊阈值的规定

  ##如果没有阈值规定，判断是否是普通的中值阈值
  #####判断应答方向，
if(!is.na(ORR_index) & !is.na(No_ORR_index)){

    if(cutoff=="median" ){
      x<- x-median(na.omit(x))
    }else if(!is.null(cutoff)){
      x<- x-cutoff
    }
        ############对ORR计算差异检验p值，fisher检验

        high_orr<-round(length(intersect(which(x>0),ORR_index))/length(which(x>0)),3)
        ##我们将0值作为低分组，这也许会影响IPS等离散marker的值
        low_orr<-round(length(intersect(which(x<=0),ORR_index))/length(which(x<=0)),3)
        
        number_matrix<-matrix(0,2,2)
        colnames(number_matrix)<-c("high","low")
        row.names(number_matrix)<-c("CR+PR","SD+PD")
        
        number_matrix[1,1]<-length(intersect(which(x>=0),ORR_index))
        number_matrix[1,2]<-length(intersect(which(x<0),ORR_index))
        number_matrix[2,1]<-length(intersect(which(x>=0),No_ORR_index))
        number_matrix[2,2]<-length(intersect(which(x<0),No_ORR_index))
        #构建理论频数矩阵
        theory_matrix<-t(matrix(apply(number_matrix,1,sum),2,1)%*%matrix(apply(number_matrix,2,sum),1,2))/sum(number_matrix)
        #如果样本总数大于40并且所有项的理论频数都大于等于5，进行不校正的卡方检验
        if(sum(number_matrix)>40 & length(which(theory_matrix<5))==0)
        {
          chisq<-chisq.test(number_matrix,correct=F)
          result<-list(high_orr=high_orr,low_orr=low_orr,ORR_p_value=chisq$p.value,ORR_95CI=NA)
          print("No correct chisq test!")
        }
        #如果样本总数大于40并且有一项的理论频数小于5并且大于等于1，则进行校正的卡方检验
        if(sum(number_matrix)>40 & length(which(theory_matrix<5))==1 &length(which(theory_matrix<1))==0)
        {
          chisq<-chisq.test(number_matrix,correct=T)
          result<-list(high_orr=high_orr,low_orr=low_orr,ORR_p_value=chisq$p.value,ORR_95CI=NA)
          print("correct chisq test!")
        }
        #不满足上述两种条件的话就进行Fisher检验
        if(sum(number_matrix)<=40 | length(which(theory_matrix<5))>1 | length(which(theory_matrix<1))>1)
        {
          fisher<-fisher.test(number_matrix)
          result<-list(high_orr=high_orr,low_orr=low_orr,ORR_p_value=fisher$p.value,ORR_95CI=paste0("(",round(fisher$conf.int[1],3),",",round(fisher$conf.int[2],3),")"))
          print("fisher test!")
        }
 
    }else if(is.na(ORR_index)){
      result<-list(high_orr=NA,low_orr=NA,ORR_p_value=NA,ORR_95CI=NA)
    }else if(is.na(No_ORR_index)){
      result<-list(high_orr=1,low_orr=1,ORR_p_value=NA,ORR_95CI=NA)
    }
  }
  }
  
return(result)
} 
