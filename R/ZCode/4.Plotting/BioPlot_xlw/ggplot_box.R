# Date:  Sun Jun 02 10:59:38 2019 ------------------------------
# Function: 箱式图相关绘图
# 
# 
###################################################################

#' @@ 箱式图加点，但是没有颜色的映射
#' @param  data_m
#' @param  x_index
#' @param  y_index
#' @param  x_text 逻辑值，T为显示x轴标签，F为不显示
#' @param  x_reorder 对x轴排序的列
#' @returnType 
#' @return 
#' 
#' @author 
ggplot_boxplot_scatter<-function(data_m,x_index,y_index,x_text=T,xlab=NULL,ylab=NULL,title=NULL,Angle=T,x_reorder=NULL,point.cex=1,x.text.size=8){
  if(is.null(x_reorder)){
    p<-  ggplot(data_m,aes(x=data_m[,x_index], y=data_m[,y_index]))
  }else{
    p<-  ggplot(data_m,aes(x=reorder(allAUC[,x_index],allAUC[,x_reorder]), y=data_m[,y_index]))
  }
  p1<- geom_boxplot(outlier.shape = NA) 
  
  ##加入点
  p2<- geom_point(position="jitter",pch=16,cex=point.cex,alpha=0.25)
  
  p3<-theme_bw()
  P4<-labs(x = xlab,y=ylab,title = title)
  p<- p+p1+p2+p3+P4
  #+
  if(!x_text){
    p<-p+theme(axis.text.x = element_blank())
  }else{
    if(Angle){
      p<-p+theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1,size=x.text.size))
    }
  }
  
  return(p)
}