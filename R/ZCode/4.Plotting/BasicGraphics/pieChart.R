#' @TODO 饼图
# inputNumeric, 输入数字型向量，其 names 为各个对象名
# outFile, 输出文件
# col, 颜色，默认FantasticFox7（需要0.config/setColors.R）
# withDesc, 是否添加描述，即在输出的饼图中，各个对象名后面添加 objValues 的值，或以百分比形式添加，默认FALSE
# percent，是否以百分比形式添加，默认TRUE
# main=""
#
#输入上面返回的list
pieChart <- function(inputNumeric=NULL, outFile=NULL, col=FantasticFox7, withDesc=FALSE, percent=TRUE, main=""){
  pdf(outFile)
  objValues <- inputNumeric
  objNames <- names(inputNumeric)
  if(withDesc){
    if(percent){
      # 添加百分比
      pct <- round(objValues/sum(objValues)*100)
      label_pct <- paste0("(", pct, "%)")
      objNames <- paste(objNames, label_pct)
    }else{
      label_values <- paste0("(", objValues, ")")
      objNames <- paste(objNames, label_values)
    }
  }
  pie(objValues, labels=objNames, col=col, main=main, border=NA)
  dev.off()
}
