#' @TODO 基于芯片探针表达矩阵获得基因表达谱
#' @param input 芯片数据，格式和GEO上下载的matrix.gz相同，形如
# > head(input[,1:5])
#      ID_REF GSM362958 GSM362959 GSM362960 GSM362961
# 1 1007_s_at     6.876     7.648     7.915     6.662
# 2   1053_at     4.651     4.283     4.250     4.105
# 3    117_at     6.775     3.796     3.380     4.483
# 4    121_at     5.578     6.213     5.579     6.590
# 5 1255_g_at     3.195     3.269     3.467     3.547
#' @param platform 芯片平台
#' @returnType data.frame
#' @return 基因表达谱，行为基因，列为样本
# 注意，如果一个基因有多个探针，则取中值
#
# > head(data_exprs_list[[1]][,1:5])
#          GSM706202 GSM706687 GSM706689 GSM706692 GSM706699
# A1BG      5.452730  6.230690  6.681850  6.953340  6.386770
# A1BG-AS1  4.714680  4.068360  5.069510  5.299990  4.228360
# A1CF      3.542300  3.461040  3.749930  3.679660  3.869915
# A2M       7.613115  7.431135  7.721075  7.717485  7.411200
# A2M-AS1   6.200160  4.029300  3.991310  4.799980  4.237210
# A2ML1     3.329145  3.249305  3.195885  3.101715  3.112690
#' @author ZGX
#
getExprs_probes2gene <- function(input=NULL, platform=c("hgu133a", "hgu133plus2")){
  probe2symbol_arr <- probes2gene_microarray(platform=platform)
  # 合并探针
  res <- merge(probe2symbol_arr, input, by="ID_REF")
  # 去除探针列
  res <- res[, -1]
  # 对每一个样本进行计算
  res_list <- list()
  for(GSM_ID in colnames(res)[2:dim(res)[2]]){
    # 一个基因多个探针取中值
    res_list[[GSM_ID]] <- tapply(res[,GSM_ID], res[,"Gene"], median)
  }
  # 合并矩阵
  resArr <- Reduce("cbind", res_list)
  # 命名
  colnames(resArr) <- colnames(res)[2:dim(res)[2]]
  return(resArr)
}
