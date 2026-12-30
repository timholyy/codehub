#' @TODO 将区间数据转换为 circos 支持的格式
#' @param  arrData, 需要转换的区间
#' @param  genome, 转换到哪种基因组，人类的区间用 hs， 小鼠的用 mm
# 人类需要从 chr1, chr2 转换为 hs1, hs2
# 小鼠需要从 chr1, chr2 转换为 mm1, mm2
#' @returnType data.frame
#' @return 转换为 circos 格式的区间矩阵
#'
#' @author ZGX
conv2circosFormat <- function(arrData, genome=c("hs", "mm")){
    chrName <- as.character(arrData[,1])
    circos.chrName <- gsub("chr", genome[1], chrName)
    arrData[,1] <- circos.chrName
    return(arrData)
}
