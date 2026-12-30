# Date:  Fri May 24 13:54:32 2019 ------------------------------
# Function: ggplot画散点图
# 
# 
###################################################################
#' @@ 散点图1: 默认20号的点，透明度为0.7，可以映射点的大小和颜色，可以加入x轴的竖线（虚线）,默认横线主题theme_calc()
#' @param  data_m 画图数据框
#' @param  x_index x轴映射的标签，字符型，为data_m中的列名
#' @param  y_index y轴映射的标签，字符型，为data_m中的列名
#' @param  size_index 点映射的大小,可以为NULL
#' @param  color_index 点映射的颜色
#' @param  x_line x轴加入虚线的坐标,这里默认为4.32，如果为 NA 则不需要加入虚线
#' @param Theme c("horizon","grid","classic") 分别为横线主题和网格主题以及无任何背景的经典主题，不同的主题适用不同的环境
#' @param title 标题，
#' @param legend T/F是否加入图例
#' @param shape_index 默认为NULL，映射点的形状。
#' @returnType 
#' @return 
#' 
#' @author 
ggplot_ScatterPlot1<-function(data_m,x_index="",y_index="",size_index="",color_index="",x_line=4.32,Theme="horizon",title="",shape_index=NULL){
  ##
  library(ggthemes)
  
    if(is.null(size_index)){
      p1<-ggplot(data_m, aes(x=data_m[,x_index], y=data_m[,y_index], color=data_m[,color_index]))
      if(is.null(shape_index)){
        p2<-geom_point(shape=20,alpha = 0.7,size=3)
      }else{
        p2<-geom_point(aes(shape=data_m[,shape_index]),alpha = 0.7,size=3)
      }
      
    }else{
      p1<-ggplot(data_m, aes(x=data_m[,x_index], y=data_m[,y_index], size=data_m[,size_index], color=data_m[,color_index]))
      if(is.null(shape_index)){
      p2<-geom_point(shape=20,alpha = 0.7)
      }else{
        p2<-geom_point(aes(shape=data_m[,shape_index]),alpha = 0.7) 
      }
    }
  
  p<-p1+p2
  # if(!isTRUE(legend)){
  #   p<-p+ theme(legend.position="none")
  # }
  ##是否加入x轴虚线
  if(!is.na(x_line)){
    p<-p+geom_vline(aes(xintercept=x_line), colour="#990000", linetype="dashed")
  }
  library(ggthemes)
  if(Theme=="classic"){
    p<-p+theme_classic()##无网格主图
  }else if(Theme=="horizon"){
    p<-p+theme_calc()##横线主题
  }else if(Theme=="grid"){
    p<-p+theme_gdocs()
  }
  p<-p+labs(x = x_index,y=y_index,title = title)
  
  # p4<-geom_hline(aes(yintercept=), colour="#990000", linetype="dashed",alpha = 0.6)
 
  return(p)
}


#' @@ 气泡图1：有外边框的点图。可以映射气泡颜色，大小和边框
#' 
#' @param  data_m
#' @param  x_index
#' @param  y_index
#' @param  size_index 气泡的大小，映射连续性数值变量
#' @param  color_index 气泡的边框颜色,这里只能映射1.0值的变量
#' @param  fill_index  气泡的填充颜色，映射字符型离散变量
#' @param  Angle 坐标轴是否倾斜
#' @param Theme c("classic","gdocs","few") 
#' @param xlab/ylab 如果为NULL则认为标签为x_index，y_index，否则输入什么值就是什么值
#' @param title 标题
#' 
#' @returnType 
#' @return 
#' 
#' @author dengchunyu 
ggplot_bubble1<-function(data_m,x_index="",y_index="",size_index="",color_index="",fill_index="",Angle=F,title="",xlab=NULL,ylab=NULL,legend=T,Theme="gdocs"){
  ##统计显著的marker
  p1<-ggplot(data_m, aes(x=data_m[,x_index], y=data_m[,y_index], size=data_m[,size_index], color=data_m[,color_index],fill=data_m[,fill_index]))
  p2<-geom_point(shape=21,alpha = 0.7) 
  
  library(ggthemes)
  if(Theme=="classic"){
    p4<-theme_classic()##无网格主图
  }else if(Theme=="gdocs"){
    p4<-theme_gdocs()##清晰线主题
  }else if(Theme=="few"){
    p4<-theme_few()##清晰线主题
  }
  p5<-theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))##坐标轴倾斜
  p6<-scale_color_manual(breaks = c("0", "1"),values=c("white", "black"))
  
  ##判断
  p_bubble<-p1+p2+p4+p6
  if(all(unique(data_m[,fill_index]) %in% c(0,1))==T){
    p_bubble<- p_bubble+scale_fill_manual(name=fill_index,breaks = c("0", "1"),values=c("#FA9F98","#48C4F5"))##气泡填充颜色，如果填充的映射为0，1，那么颜色为红蓝
  }
  
  ##是否倾斜x轴标签
  if(Angle){
    p_bubble<- p_bubble+p5
  }
  ##判断是否改变xy轴标签
  if(is.null(xlab)){
    xlab<-x_index
  }
  if(is.null(ylab)){
    ylab<-y_index
  }
  p_bubble<-p_bubble+labs(x = xlab,y=ylab,title = title)
  #是否去掉所有图例
  if(!legend){
    p_bubble<-p_bubble+ theme(legend.position = "none")
  }
  
  return(p_bubble)
  
}

#' @@ 无外环点气泡图，和ggplot_bubble1的区别是，这里映射点的透明度，点的大小等,点的形状为20
#' @param  color_index 点的颜色映射，可以为NULL
#' @param  color 点的颜色，
#' 其他解释同上
#' @returnType 
#' @return 
#' 
#' @author
ggplot_bubble2<-function(data_m,x_index="",y_index="",size_index="",color_index=NULL,alpha_index,color="",Angle=F,title="",xlab=NULL,ylab=NULL,legend=T){
  ##统计显著的marker
  if(is.null(color_index)){
    p1<-ggplot(data_m, aes(x=data_m[,x_index], y=data_m[,y_index], size=data_m[,size_index], color=data_m[,color_index])) 
  }else{
    p1<-ggplot(data_m, aes(x=data_m[,x_index], y=data_m[,y_index], size=data_m[,size_index])) 
  }
  
  p2<-geom_point(shape=20,colour=color,aes(alpha = data_m[,alpha_index])) 
  
  p4<-theme_gdocs()##清晰线主题
  p5<-theme(axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))
  ##坐标轴倾斜
  
  ##判断
  p_bubble<-p1+p2+p4
  
  ##是否倾斜x轴标签
  if(Angle){
    p_bubble<- p_bubble+p5
  }
  if(is.null(xlab)){
    xlab<-x_index
  }
  if(is.null(ylab)){
    ylab<-y_index
  }
  p_bubble<-p_bubble+labs(x = xlab,y=ylab,title = title)
  #是否去掉所有图例
  if(!legend){
    p_bubble<-p_bubble+ theme(legend.position = "none")
  }
  
  return(p_bubble)
  
} 
