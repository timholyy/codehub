# Date:  Sat Feb 16 10:13:20 2019 ------------------------------
# Function: 运行函数，计算所有预测子在不同数据中的森林图展示
# 
# 
###################################################################

#' @@ 绘制森林图
#' @param  data_glm 图片存储位置
#' @param text_index 文本标签
#' @param mean_index 均值or的标签
#' @param lower_index 低or标签
#' @param upper_index 高or标签
#' @param title 森林图标题默认为空格
#' @param xlab x轴标签默认为空格
#' @param is.summary 向量，汇总的行
#' @returnType 
#' @return 
#' 
#' @author 
Foresplot<-function(data_glm,text_index,mean_index,lower_index,upper_index,title=" ",xlab=" ",is.summary=c()){
  library(forestplot)
  p<-forestplot(data_glm[,text_index],##文本矩阵
             mean=data_glm[,mean_index],##效应值
             lower=data_glm[,lower_index],##效应值下置信区间
             upper=data_glm[,upper_index],##效应值上置信区间
             graph.pos="right",##森林图摆放的位置,为文本数量加1
             zero=1,##无效线
             cex=0.9, 
             fn.ci_norm=fpDrawPointCI,
             is.summary=is.summary,
             #hrzl_lines=hrzl_lines,#给森林图添加方框
             lineheight = "auto", 
             boxsize=0.5, 
             colgap=unit(4,"mm"),
             title=title,
             xlab=xlab,
             graphwidth = unit(30,"mm"), ##控制森林图的大小
             txt_gp=fpTxtGp(label=gpar(cex=1.1),
             xlab=gpar(cex = 1.2),
             ticks=gpar(cex=0.7)),
             col=fpColors(box="#1c61b6", lines="#1c61b6", zero = "gray50",summary="#B6761C"), ##调整森林图颜色
             lwd.zero=2, ##无效线的宽度
             clip=c(0,4),## 森林图横坐标显示范围（也即效应值的显示范围）
             lwd.ci=2, ## 森林横线的宽度
             #ci.vertices=TRUE, 
             ci.vertices.height = 0.1,
             new_page = FALSE
  )
  return(p)
}

