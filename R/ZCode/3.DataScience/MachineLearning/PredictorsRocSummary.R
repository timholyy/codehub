#' @TODO ROC曲线-绘制预测子的ROC曲线
#' @discription 绘制预测子的ROC曲线
#' @param  predictors 预测子，行为样本，列为预测子，要求必须为数值型，输入为data.frame 
#' @param  response 应答变量，数值型变量（0：非应答；1：应答） 
#' @returnType list（data.frame,vector)
#' @return 返回list包含一个数据框：第一列为敏感度，第二列为特异度，第三列为预测子的名字；一个向量：所有预测子的ＡＵＣ;
#'         一个向量：所有预测子95%的置信区间
#' @param pdf.direction PDF图片输出参数，取值为（NULL,"G:/../../"),默认为NULL，直接在图形窗口输出；字符串路径，指定输出路径
#' @author zhujiali
ROC <- function(predictors,response){
  require(pROC)
  require(ggplot2)
  # 构建一个数据框存储所有预测子的敏感度和特异度以及预测子名字；一个向量存储所有预测子的AUC
  sensitivities<-c();specificities<-c();name<-c();AUC<-c();AUC_95CI<-c()
  
  for(i in 1:ncol(predictors)){
    # 判断得分中非NA的个数，如果小于10则去掉
    L <- length(which(is.na(predictors[,i])== F))
    if(L>=10){
      myroc<-roc(response,predictors[,i],ci=T)
      sensitivities<-c(sensitivities,myroc$sensitivities)
      specificities<-c(specificities,myroc$specificities)
      name<-c(name,rep(colnames(predictors)[i],length(myroc$sensitivities)))
      AUC<-c(AUC,myroc$auc)
      ci<-paste0("(",round(myroc$ci[1],3),",",round(myroc$ci[2],3),")")
      AUC_95CI<-c(AUC_95CI,ci)
    }else{
      AUC<-c(AUC,NA)
      AUC_95CI<-c(AUC_95CI,NA)
    }
  }
  names(AUC)<-colnames(predictors)
  result0<-data.frame(sensitivities,specificities,name)
  result<-list(roc=result0,AUC=AUC,AUC_95CI=AUC_95CI)
  return(result)
}