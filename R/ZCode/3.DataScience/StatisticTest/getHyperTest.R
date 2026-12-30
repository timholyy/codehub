#' @TODO 超几何检验
#' @param  querySet  query数量
#' @param  sourceSet  source数量
#' @param  intersectSet  交集数量
#' @param  background  background数量
#' @param  lower.tail
#' @param  log.p
#' @returnType  向量
#' @return  pvalue, 交集占qureySet的比例(ratioQuery), 交集占qureySource的比例(ratioSource)
#'
#' @author  ZGX
# querySet, sourceSet, background，都是向量
# 返回 p.value
getHyperTest <- function(querySet=NULL, sourceSet=NULL, intersectSet=NULL, background=NULL, lower.tail=FALSE, log.p=FALSE){
  # 如果intersectSet为空
  # if(is.null(intersectSet)){
  #   # 如果输入的是几何
  #   M <- length(sourceSet)
  #   n <- length(querySet)
  #   m <- length(intersect(querySet, sourceSet))
  #   N <- length(background)
  # }else{
  # 如果输入的都是数字
  M <- sourceSet
  n <- querySet
  m <- intersectSet
  N <- background
  # }
  # 判断是否有交集
	if(m>0){
    # 如果是，超几何
    p.value <- phyper(m, M, (N-M), n, lower.tail=lower.tail, log.p=log.p)
  }else{
    # 否则，返回NA
    p.value <- NA
  }
  # 构建返回向量
  ratioQuery <- m/n
  ratioSource <- m/M
  res <- c(p.value, ratioQuery, ratioSource)
  names(res) <- c("pvalue", "ratioQuery", "ratioSource")
	return(res)
}
