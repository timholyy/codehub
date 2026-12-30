#' @@ tximportDESeq2Diff 
#' @note 利用tximport包 和 DESeq2包对kallisto的结果计算差异表达
#' 主要步骤：（1）基于tximport包将转录本水平表达转换为基因水平表达
#' tximport 支持salmon和kallisto的转录本和基因表达转换，导入kallisto/salmon定量的转录本 count值，将同一个基因转录本异构体加和，计算出基因水平的count和TPM
#'           （2）基于DESeq2包计算差异表达
 
####支持证据
#' salmon官网上有直接说明可以使用tximport包将转录本水平表达转换为基因水平表达
#' kallisto并没有直接的说明可以直接用tximport进行转录本和基因水平表达的转换，kallisto的开发人员推荐使用他们开发的专门适用kallisto下游分析sleuth软件进行处理
#' 但是确实有许多发表的文章使用了kallisto + tximport衔接运行 

#' @param kallisto.quantDir : 每个样本的kallisto结果所在的根目录，因为kallisto是对样本逐个运行，所以一个样本自成一个文件夹，这里需要提供所有样本文件夹所在的根目录
#' @param is.RefGencode TRUE/FALSE，kallisto/salmon建立index时使用的参考转录组是否是gencode，推荐使用gencode转录组。如果为真，则tx2gene可以为NULL。但如果用户给定了tx2gene，即使是gencode注释类型，程序也会直接采用用户给定的tx2gene
#' @param tx2gene  data.frame，转录本和基因的对应关系，要求第一列为转录本id，第二列为基因id，要求和参考转录组使用的版本一致，否则可能会出现转录本和基因的版本不一致情况，导致无法匹配。
#'                 如果gencodeAnnotation为TRUE时，则可以为NULL
#' @param txOut TRUE/FALSE 如果为TRUE，则不进行转录本到基因水平表达的转换，因此默认设为FALSE
#' @param countsFromAbundance 设置从转录本abundance估计基因count的方式。支持三种方式"no"、"scaledTPM"和"lengthScaledTPM"，通常情况下选择"no"。
#'                            （1）tximport默认为no，即直接从定量软件中加和同一个基因转录本count值；
#'                            （2）scaledTPM，基于library size和定量软件计算出TPM重新估计count然后加和；
#'                            （3）lengthScaledTPM，基于library size、所有样本中平均转录本长度和定量软件计算出TPM重新估计count然后加和
#'                            （4）在 tximport version 1.10 之后又添加了新的选项 "dtuScaledTPM" 这个仅用于txOut = TRUE即计算转录本水平表达时
#'                            scaledTPM、lengthScaledTPM 两种方式不是直接加和软件估计的转录本count值，这种方式能够帮助矫正文库差异和转录本长度
#' @param layout : 2列，1)样本id（列名为Sample）；
#'                      2)样本表型分组(列名为Condition，表示样本标签是case/control)
#' @param outDir 结果输出目录
#' @returnType 
#' @return 
#' 
#' @author 

#' @returnType list
#' @return 
#' 

tximportDESeq2Diff <- function(kallisto.quantDir, is.RefGencode = FALSE, tx2gene, txOut = FALSE, countsFromAbundance = c("no", "scaledTPM", "lengthScaledTPM"), layout, outDir){
  library("tximport")
  library("readr")
  library("DESeq2")
  ###  
  #' 1.整合所有样本的表达
  #' 整合count文件，要求表型矩阵的行名同count矩阵的列名
  ################################
  abundance.file <- file.path(kallisto.quantDir, layout$Sample, pattern = "abundance.tsv")
  names(abundance.file) <- layout$Sample
  
  ###  
  #' 2.利用tximport包将转录本的表达转为基因的表达
  #' txi 为一个list，包含abundance，counts, length 三个对象
  ################################
  txi <- tximport(files = abundance.file, type = "kallisto", tx2gene = tx2gene, txOut = txOut, countsFromAbundance = countsFromAbundance) 

  ###  
  #' 3.利用DESeq2包计算基因的差异表达
  #' 
  ################################
  
  ddsTxi <- DESeqDataSetFromTximport(txi, colData = layout, design = ~ Condition)
  dds <- DESeq(ddsTxi)
  dds <- dds[rowSums(counts(dds)) > 1, ]#过滤掉所有样本中和小于1的基因  
  #替换异常值
  dds <- replaceOutliersWithTrimmedMean(dds)
  #提取结果
  DESeq2.res <- results(dds, cooksCutoff = FALSE)
  DESeq2.res <- DESeq2.res[order(DESeq2.res$padj),] 
  
  save(DESeq2.res, file = paste0(outDir, "/DESeq2.res.RData"))  
  return(DESeq2.res)
}
