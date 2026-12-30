# Date:  Fri May 24 14:09:45 2019 ------------------------------
# Function: ggplot画柱状图
# 
# 
###################################################################

#' @@ ggplot_bar1是简单的初级绘图版本
#' 导入Order_ggplot.R函数
#' 
#' 1.没有图例，因为这里的图比较简单，所以去掉图例
#' 2.柱子是竖着的，
#' 3.可映射柱子颜色fill，NULL为选择不映射
#' 4.经典主题，没有网格
#' @param  data_m 画图数据框（可能需要melt）
#' @param  x_index x轴映射的列名，需要加引号，改列是字符型,可以是因子型
#' @param  y_index y轴映射的列名，需要加引号，改列是数值型
#' @param  fill_index 映射柱子颜色，一般为离散数值型标签
#' @param  Angle F，或者数字，数字为倾斜的角度。是否讲x轴坐标倾斜(为了防止x轴坐标互相重叠)
#' @returnType 图形数据
#' @return p
#' 
#' @author 邓春玉
ggplot_bar1<-function(data_m,x_index,y_index,fill_index=NULL,Angle=F,title="",is_titlex=F,legend=T,Coord=F,bar_text=F){
  if(is.null(fill_index)){
    p1<-ggplot(data_m, aes(x=data_m[,x_index], y=data_m[,y_index]))
    p2<-geom_bar(position = "dodge",stat = "identity",fill="#EFAAAA")
  }else{
    p1<-ggplot(data_m, aes(x=data_m[,x_index], y=data_m[,y_index],fill=data_m[,fill_index]))
    p2<-geom_bar(position = "dodge",stat = "identity")
  }
  
  
  ##去掉图例
  p4<-guides(fill=FALSE)
  ##经典主题
  p3<-theme_classic()
  ##设置xy轴的标签和标题
  p5<-labs(x = x_index, y = y_index, title = title)
  ##将x轴倾斜
 
  ##将x轴子标题去掉
  p7 <-  theme(axis.title.x=element_blank())
  if(Coord & bar_text){
    p8<-coord_flip()
    p9<- geom_text(aes(label = y),vjust=-1)
    p<-p1+p2+p9+p8+p3+p5
  }else{
    p<-p1+p2+p3+p5
  }
  #p<-p1+p2+p3+p5
  if(!legend){
    p<-p+p4
  }
  if(Angle){
    p6<-theme(axis.text.x = element_text(angle = Angle,vjust = 1,hjust = 1))
    p<- p+p6
  }
  if(!is_titlex){
    p<- p+p7
  }
  
  return(p)
}

#' @@ ggplot画柱状图，状图上加有数字
#' @returnType 
#' @return 
#' 
#' @author 
ggplot_bar2<-function(data_m=allAUC,x_index,bar_y_index,point_y_index){
  
  p<-ggplot(data_m,aes(x=data_m[,x_index]))
  p<-p+ geom_bar(aes(y=data_m[,bar_y_index]),
             stat="identity",fill="lightblue")
  
  p<-p+ geom_point(aes(y=data_m[,point_y_index]),color="orange")
  p<-p+ theme_bw()
  p<-p+ theme(axis.text.x = element_text(size=6,vjust = 1, 
                                     hjust = 1, angle =45))
  return(p)
}
