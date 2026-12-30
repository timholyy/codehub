#' @TODO 标准化表达谱数据，raw read counts以及各种标准化方法的互相转换（正在处理）
#' @param input 输入counts或标准化后的矩阵，行为列为
#' @param from 输入矩阵类型
#' @param to 准换后类型
#' @param effLen 基因长度
#' @param method 标准化方法
#' @returnType data.frame
#' @return 转换后的表达谱矩阵
#'
#' @author ZGX
#
convert_normalized_read_counts <- function(input=NULL, from="counts", to="TPM", effLen=NULL, method="DESeq2"){
# # https://github.com/AAlhendi1707/countToFPKM
#   countToTpm <- function(counts, effLen){
#     rate <- log(counts) - log(effLen)
#     denom <- log(sum(exp(rate)))
#     exp(rate - denom + log(1e6))
#   }
#    
#   countToFpkm <- function(counts, effLen){
#     N <- sum(counts)
#     exp( log(counts) + log(1e9) - log(effLen) - log(N) )
#   }
#    
#   fpkmToTpm <- function(fpkm){
#     exp(log(fpkm) - log(sum(fpkm)) + log(1e6))
#   }
#    
#   countToEffCounts <- function(counts, len, effLen){
#     counts * (len / effLen)
#   }
  # https://haroldpimentel.wordpress.com/2014/05/08/what-the-fpkm-a-review-rna-seq-expression-units/
  # https://haroldpimentel.wordpress.com/2014/12/08/in-rna-seq-2-2-between-sample-normalization/
  # https://groups.google.com/forum/#!topic/rsem-users/IaZmviqghJc
  # http://www.plob.org/2016/02/11/9222.html
  # Ref: Measurement of mRNA abundance using RNA-seq data: RPKM measure is inconsistent among samples. Theory Biosci. 2012 (https://pubmed.ncbi.nlm.nih.gov/22872506/)



  #' @TODO 标准化表达谱数据
  #' @param input 输入counts矩阵
  #' @param method 标准化方法
  #' @returnType data.frame
  #' @return 标准化后的reads counts
  #'
  #' @author ZGX
  #
  scale_read_count <- function(input=NULL, method=c("DESeq2")){
    res <- NA
    if(method=="DESeq2"){
      library(DESeq2)
      countData <- as.matrix(input)
      # 小数的四舍五入 
      countData <- round(countData)
      # 标准化 
      pData <- data.frame(phenotype=factor((colnames(countData))))
      dds <- DESeqDataSetFromMatrix(countData = countData, colData = pData, design = ~ phenotype)
      vsd <- varianceStabilizingTransformation(dds, blind=TRUE)
      res <- assay(vsd)
      colnames(res) <- colnames(countData)
    }
    return(res)
  }
  
  # ################################################################################
  # # An example
  # ################################################################################
  # cnts <- c(4250, 3300, 200, 1750, 50, 0)
  # lens <- c(900, 1020, 2000, 770, 3000, 1777)
  # countDf <- data.frame(count = cnts, length = lens)
  #  
  # # assume a mean(FLD) = 203.7
  # countDf$effLength <- countDf$length - 203.7 + 1
  # countDf$tpm <- with(countDf, countToTpm(count, effLength))
  # countDf$fpkm <- with(countDf, countToFpkm(count, effLength))
  # with(countDf, all.equal(tpm, fpkmToTpm(fpkm)))
  # countDf$effCounts <- with(countDf, countToEffCounts(count, length, effLength))
}
 