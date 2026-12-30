#' @TODO 处理基于TCGAbiolinks下载的表达谱，转换基因ID并保留唯一的样本
#' @param  input 输入TCGAbiolinks下载的表达谱，行为基因，列为样本
# > head(data_exprs_FPKM[,1:5])
#                 TCGA-CK-4950-01A-01R-1723-07 TCGA-G4-6294-01A-11R-1774-07
# ENSG00000000003                   27.9819961                   69.5563550
# ENSG00000000005                    0.3489646                    0.1985719
# ENSG00000000419                   28.6584060                   67.0656413
# ENSG00000000457                    1.8421046                    2.4803167
# ENSG00000000460                    1.7737088                    1.9752473
# ENSG00000000938                    3.0028422                    0.5214846
#
#' @param  from 将行名从from转换为to，并去除duplicates，默认ENSEMBL
#' @param  to 将行名从from转换为to，并去除duplicates，默认SYMBOL
#' @param  sample_pattern 保留哪些样本，例如O1A是原发，11A是癌旁。注意如果这里的向量长度为一，则返回patient-level TCGA ID，如果长度>1，则返回具有样本后缀的TCGA ID，从而能够区分正常和转移等
#' @returnType data.frame
#' @return 清理后的表达矩阵
# > head(res[,1:5])
#          TCGA.CK.4950 TCGA.G4.6294 TCGA.A6.3807 TCGA.AA.3846 TCGA.F4.6703
# TSPAN6     27.9819961   69.5563550    45.706882   57.7302911     8.306268
# TNMD        0.3489646    0.1985719     1.833405    0.2120907     2.181479
# DPM1       28.6584060   67.0656413    54.345618   78.9708356    23.095241
# SCYL3       1.8421046    2.4803167     1.934595    2.9907776     2.459404
# C1orf112    1.7737088    1.9752473     1.835829    2.3135551     1.307118
# FGR         3.0028422    0.5214846     3.549767    1.3620447    14.718562
#'
#' @author ZGX
#
subset_Exprs_TCGA <- function(input=NULL, from="ENSEMBL", to="SYMBOL", sample_pattern=c("01A", "11A")){
  # 将ENSEMBL ID转换为SYMBOL
  input <- data.frame(ENSEMBL=rownames(input), input)
  ENSEMBL2SYMBOL <- id_convert(input=rownames(input), from=from, to=to, database="org.Hs.eg.db")
  res <- merge(ENSEMBL2SYMBOL, input, by=from)
  # 去除重复基因
  dup_genes <- unique(res[which(duplicated(res[, to])), to])
  res <- res[which(!(res[, to] %in% dup_genes)), ] 
  rownames(res) <- res[, to]
  res <- res[, -c(1:2)]
  # 提取特定样本subset
  if(!is.null(sample_pattern)){
    # 提取样本后缀
    sample_suffix <- substring(colnames(res), first=14, last=16)
    res <- res[, which(sample_suffix %in% sample_pattern)]
    # 对于同一个speices删除生物学重复
    dup_idx <- which(duplicated(substring(colnames(res), first=1, last=16)))
    if(length(dup_idx)>0){
      res <- res[, -dup_idx]
    }
    # 重命名列名
    if(length(sample_pattern)>1){
      colnames(res) <- substring(colnames(res), first=1, last=16)
    }else{
      colnames(res) <- substring(colnames(res), first=1, last=12)
    }
  }
  return(res)
}