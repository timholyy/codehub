#' @TODO 芯片表达谱探针-基因SYMBOL转换
#' @param platform 芯片平台
#' @returnType data.frame
#' @return 转换后的矩阵，两列，第一列为探针，第二列为基因
# > head(probe2symbol)
#      ID_REF   Gene
# 1   1053_at   RFC2
# 2    117_at  HSPA6
# 3    121_at   PAX8
# 4 1255_g_at GUCA1A
# 5   1316_at   THRA
# 6   1320_at PTPN21
#' @author ZGX
#
probes2gene_microarray <- function(platform=c("hgu133a", "hgu133plus2")){
  probe2symbol <- NA
  if(platform[1]=="hgu133a"){
    library(hgu133a.db)
    mapped_probes <- mappedkeys(hgu133aSYMBOL)
    probe2symbol <- as.data.frame(hgu133aSYMBOL[mapped_probes])
  }
  if(platform[1]=="hgu133plus2"){
    library(hgu133plus2.db)
    mapped_probes <- mappedkeys(hgu133plus2SYMBOL)
    probe2symbol <- as.data.frame(hgu133plus2SYMBOL[mapped_probes])
  }
  if(platform[1]=="illuminaHumanv3"){
    library(illuminaHumanv3.db)
    mapped_probes <- mappedkeys(illuminaHumanv3SYMBOL)
    probe2symbol <- as.data.frame(illuminaHumanv3SYMBOL[mapped_probes])
  }
  colnames(probe2symbol) <- c("ID_REF", "Gene")
  return(probe2symbol)
}
