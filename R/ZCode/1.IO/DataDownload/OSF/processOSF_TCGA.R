#' @TODO 处理从OSF下载的数据(TCGA)
# OSF提供：使用kallisto处理的TCGA和CCLE数据
# https://osf.io/gqrz9/
#' @param  cancerType 癌症类型缩写
#' all.cancerTypes <- list.dirs(path = "/IData/TCGA", full.names = FALSE, recursive = FALSE)[-1]
# [1] "ACC"  "BLCA" "BRCA" "CESC" "CHOL" "COAD" "DLBC" "ESCA" "GBM"  "HNSC"
# [11] "KICH" "KIRC" "KIRP" "LAML" "LGG"  "LIHC" "LUAD" "LUSC" "MESO" "OV"
# [21] "PAAD" "PCPG" "PRAD" "READ" "SARC" "SKCM" "STAD" "TGCT" "THCA" "THYM"
# [31] "UCEC" "UCS"  "UVM"
#' @param  saveDir 处理好的表达数据存放目录，输出的文件名为PCG_exClass_expData.RData，存储的对象名为gene_expData
#' @param  exClass 表达谱数据类型，"tpm"还是"counts"

#' @returnType data.frame
#' @return 处理好的表达数据矩阵
#' 
#' @author ZGX
#
processOSF_TCGA <- function(cancerType=NULL, saveDir=NULL, exClass=c("tpm", "counts"), only_PCGs=TRUE, dir_OSF="~/Documents/Data/OSF/"){
  #1、读入原始read count文件，行名为基因ID, 列名为barcode
  input_file <- paste0(dir_OSF, "TCGA-", cancerType, "/TCGA_", cancerType, "_", exClass[1], ".tsv")
  # input_file <- paste0("/IData/TCGA/",cancerType, "/OSF_expression/TCGA_", cancerType,"_", exClass, ".tsv")
  expData <- read.table(file = input_file, sep = "\t", stringsAsFactors = FALSE, row.names = 1, header = TRUE)
  # 是否只提取protein-coding gene表达
  if(only_PCGs){
    GeneType <- sapply(rownames(expData), function(id) {
      temp <- unlist(strsplit(id, "\\|"))
      return(temp[8])
    })
    ex_idx <- which(GeneType == "protein_coding")
    expData <- expData[ex_idx, ]
  }
  # 将同一个基因的转录本表达相加
  #protein-coding gene的ENSGid，去掉版本号
  ENSGid_PCG <- sapply(rownames(expData), function(id) {
    temp <- unlist(strsplit(id, "\\|"))[2]
    return(gsub("\\..*", "", temp))
  })
  gene_expData <- rowsum(expData, group = ENSGid_PCG)
  if(!is.null(saveDir)){
    save(gene_expData, file = paste0(saveDir, "/PCG_", exClass, "_expData.RData"))
  }
  return(gene_expData)
}  

