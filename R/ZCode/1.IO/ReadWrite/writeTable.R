#' @TODO 写出表格
#' @param data 需要输出的文件
#' @param outfile 输出文件路径
#' @param append 是否在已有文件后面续写
#' @param col.names 是否输出列名
#' @param row.names 是否输出行名
#' @param na 数据中的NA以什么输出，默认输出"NA"
#' @returnType 
#' @return 
#'
#' @author ZGX
writeTable <- function(data=NULL, outfile=NULL, append=FALSE, col.names=TRUE, row.names=FALSE, na="NA"){
  write.table(data, outfile, quote=FALSE, col.names=col.names, row.names=row.names, sep="\t", append=append, na=na)
}
