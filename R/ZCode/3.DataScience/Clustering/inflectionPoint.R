#' @TODO 求曲线拐点
#' @param input 需要求拐点的一组数值向量
#' @returnType numeric
#' @return 拐点值
#'
#' @author JZD
inflectionPoint <- function(input=NULL){
  #密度曲线
  input.density <- density(input)$y
  #密度变化量
  input.density.diff <- diff(input.density)
  #所有点的两侧变化
  point.left <- input.density.diff[-length(input.density.diff)]
  point.right <- input.density.diff[-1]
  point.status.sign <- sign(point.left) + sign(point.right)
  #拐点位置，极值点
  inflection.point.index <- which(point.status.sign == 0) + 1
  #拐点，仅返回密度最大对应的拐点
  inflection.point <- density(input)$x[inflection.point.index][which.max(input.density[inflection.point.index])]
  return(inflection.point)
}