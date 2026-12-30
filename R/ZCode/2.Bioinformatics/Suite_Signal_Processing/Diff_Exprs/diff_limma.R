#' @TODO 计算样本间差异--limma(芯片/数据服从正态分布)
#' @param inputData 输入的原始read counts矩阵。行为基因，列为样本。
# > head(inputData[,1:5])
#          GSM710744 GSM710745 GSM710790 GSM710791 GSM710798
# A1BG      5.518920  5.828510  7.148920  5.810060  5.643310
# A1BG.AS1  4.330780  4.088290  4.867040  4.688010  4.435090
# A1CF      3.532585  3.787120  3.839065  3.477490  3.663250
# A2M       7.530910  6.853575  7.206185  7.668535  7.574425
# A2M.AS1   4.285720  4.876830  4.286050  5.022010  4.347110
# A2ML1     3.113415  3.308265  3.471325  3.185030  5.622850
#' @param colData 输入的样本注释矩阵。colData的行名与countData的列名一致。
# > head(colData)
#                 Treatment
# GSM710744 Prechemotherapy
# GSM710745 Prechemotherapy
# GSM710790 Prechemotherapy
# GSM710791 Prechemotherapy
# GSM710798 Postchemotherapy
# GSM710799 Postchemotherapy
#' @param contrast 设定在计算差异表达的时候如何进行比较
#' foldchange= contrast[1]/contrast[2]
#' @param log2trans 是否对inputData进行log2(x+1)转换
#' @param adjust.method padj校正方法
#' @param pval_cutoff padj阈值
#' @param log2fc_cutoff log2-transformed fold change阈值
#' @returnType data.frame
#' @return 差异表达矩阵，如果没有则NA
#
#' @author ZGX
#
diff_limma <- function(inputData=NULL, colData=NULL, contrast_name=c("Prechemotherapy", "Postchemotherapy"), log2trans=TRUE, adjust.method=c("BH", "fdr", "none"), pval_cutoff=0.05, log2fc_cutoff=1){
  # limma的核心函数是lmFit和eBayes， 前者是用于线性拟合，后者根据前者的拟合结果进行统计推断。
  library(limma)
  print(contrast_name)
  # 设定比较design（分组对象）
  print("Creating design matrix ...")
  design_diff <- matrix(0, nrow=dim(colData)[1], ncol=length(contrast_name))
  rownames(design_diff) <- rownames(colData)
  colnames(design_diff) <- contrast_name
  for(i in 1:length(contrast_name)){
    design_diff[which(as.character(colData[,1])==contrast_name[i]), i] <- 1
  }
  print(head(design_diff))
  # > head(design_diff)
  #           Prechemotherapy Postchemotherapy
  # GSM710744                    0                     0
  # GSM710745                    0                     0
  # GSM710790                    0                     0
  # GSM710791                    0                     0
  # GSM710798                    0                     0
  # 是否log2(x+1)转换
  if(log2trans){
    inputData <- log2(inputData+1)
  }
  # 线性拟合
  # lmFit至少需要两个输入，一个是表达矩阵，一个是分组对象。
  # 表达矩阵必须是matrix类数据结构，每一列都是存放一个样本，每一行是一个探针信息或者是注释后的基因名。
  print("Fitting ...")
  fit <- lmFit(inputData, design_diff)
  # 构建对比模型，比较两个实验条件下表达数据
  contrast.matrix <- makeContrasts(contrasts=paste(contrast_name, collapse="-"), levels=contrast_name)
  # 根据对比模型进行差值计算 
  fit2 <- contrasts.fit(fit, contrast.matrix) 
  # 贝叶斯检验
  fit3 <- eBayes(fit2) 
  # 生成所有基因的检验结果报告
  print("Getting results ...")
  res <- topTable(fit3, coef=1, adjust.method=adjust.method[1], number=dim(inputData)[1])
  # 是否过滤 padj
  if(!is.null(pval_cutoff)){
    res <- res[which(res[,"adj.P.Val"]<pval_cutoff),]
  }
  # 是否过滤log2-transformed fold change
  if(!is.null(log2fc_cutoff)){
    res <- res[which(abs(res[,"logFC"])>log2fc_cutoff),]
  }
  if(dim(res)[1]>0){
    return(res)
  }else{
    return(NA)
  }
}

# 测序数据的时候需要参考下面
# 15.4 Differential expression for RNA-seq: limma-trend
# If the sequencing depth is reasonably consistent across the RNA samples, then the simplest and mostrobust approach to 
# differential exis to use limma-trend. This approach will usually work well if the ratio of the largest library size to
# the smallest is not more than about 3-fold.
# 
# 15.5 Differential expression for RNA-seq: voom 
# When the library sizes are quite variable between samples, then the voom approach is theoretically more powerful than limma-trend. 
# In this approach, the voom transformation is applied to the normalized and filtered DGEList object
# https://www.bioconductor.org/packages/devel/bioc/vignettes/limma/inst/doc/usersguide.pdf