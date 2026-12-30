#' @TODO 输出corrplot
#' @param inputData 输入的数据矩阵
#' @param pvalueArr 匹配的pvalue矩阵
#' @returnType
#' @return
#'
#' @author ZGX
#' NOTE
getCircleHeatmap <- function(inputArr=NULL, pvalueArr=NULL, outfile=NULL, is.corr=FALSE, col=NULL, title = "", order="original", hclust.method="ward", sig.level=0.05, pch.cex=0.4, tl.col="black", width=7, height=7){
  #col2 <- colorRampPalette(rev(c("#67001F", "#B2182B", "#D6604D", "#F4A582", "#FDDBC7", "#FFFFFF", "#D1E5F0", "#92C5DE", "#4393C3", "#2166AC", "#053061")))
  #order = c("original", "AOE", "FPC", "hclust", "alphabet")
  #hclust.method = c("complete", "ward", "ward.D", "ward.D2", "single", "average", "mcquitty", "median", "centroid")
  #checkDir(dirname(outFile))
  library(corrplot)
  pdf(outfile, width=width, height=height)
  reValue <- corrplot(inputArr, p.mat=pvalueArr, method="circle", is.corr=is.corr, col=col, title=title, order=order, hclust.method=hclust.method, sig.level=sig.level, pch.cex=pch.cex)
  dev.off()
  return(reValue)
}
