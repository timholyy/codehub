#' @@ ggplot图辅助函数,对图形进行排序
#' 由于ggplot会自动给图形进行排序，但是有的时候我们需要将ggplot按照某一个值的升序或者降序对图形进行排序，此时需要进行因子类型的转换
#' @param data_m  即将进行画图的数据框，（未经过melt的数据框）
#' @param factor_col  进行排序的标签列名
#' @param order_col  含有排序的值的列名
#' @param decreasing 升序还是降序，默认为F：升序，T：降序
#' @param  
#' @returnType 
#' @return 
#' 
#' @author 邓春玉
Order_ggplot<-function(data_m,factor_col,order_col,decreasing = FALSE){
  ##排序
  data_m<-data_m[order(data_m[,order_col]),]
  ##转为因子型
  data_m[,factor_col]<-factor(data_m[,factor_col],levels = data_m[,factor_col] )
  ##
return(data_m)
}