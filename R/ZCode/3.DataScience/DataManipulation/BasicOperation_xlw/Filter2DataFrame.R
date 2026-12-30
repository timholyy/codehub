# Date:  Sun May 05 20:42:23 2019 ------------------------------
# Function: 两个数据集进行过滤
# 
# 注：第一个数据框为表达谱，表达谱的行名为样本名，第二个数据框为临床样本，其中有一列为样本名
###################################################################

#' @@ 过滤两个数据框，使得两个数据框的样本名相同并且顺序相同相同  
#' 
#' @param  DataFrame1 数据框1:表达谱或者以行为样本名列为其他的数据框
#' @param  DataFrame2 数据框2：临床样本集，其中一列必须是和数据框1对应的样本名列
#' @param  Patient_index 数据框2中的样本列的名字
#' @param  Main_index c(NA,"Expression_df","Clinical_df")主要以哪个数据为主，主要的这个数据不进行任何的删改，另一个数据变换成主要数据的行顺序和行数。方便数据bind，默认为
#' @returnType list
#' @return ist(dataframe1,dataframe2)
#' 
#' @author 邓春玉
Filter2DataFrame<-function(Expression_df=result_score,Expression_index=NA,Clinical_df=clinical_result,Patient_index="Patient"){
  
    
  if(is.na(Expression_index)){
    
    Expression_df<-Expression_df[na.omit(match(Clinical_df[,Patient_index],rownames(Expression_df))),]
    Clinical_df<-Clinical_df[na.omit(match(rownames(Expression_df),Clinical_df[,Patient_index])),]
    
  }else{
    
    Expression_df<-Expression_df[na.omit(match(Clinical_df[,Patient_index],Expression_df[,Expression_index])),]
    Clinical_df<-Clinical_df[na.omit(match(Expression_df[,Expression_index],Clinical_df[,Patient_index])),]
    
  }
  
  return(list(Expression_df,Clinical_df))
}
