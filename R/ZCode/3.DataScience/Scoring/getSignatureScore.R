#' @TODO 生成signature score矩阵
#' @param inputArr 输入矩阵，一定要有列名，且列名是能够被signatureList覆盖的1
# > head(inputArr[,1:5])
#                  HLA-DRB1          BTLA      VCAM1     STAT1 TNFRSF14
# TCGA.3L.AA1B.01  82.28072  6.299948e-01  7.5297840  35.06012 72.03769
# TCGA.4N.A93T.01 134.22310  8.999935e-02  0.8799915  26.62013 71.27774
# TCGA.4T.AA8H.01  19.41939  8.999935e-02  0.2999926  16.95002 46.44878
# TCGA.5M.AAT4.01  13.79999 -1.089298e-08  1.7900430  25.59063 40.79908
# TCGA.5M.AAT6.01 401.53900  8.200261e-01 16.2798000 142.09280 96.78322
# TCGA.5M.AATE.01  23.75961  8.000192e-02  3.4299310  38.53941 59.12005
#' @param signatureList 包含每一个signature相关基因的list，例如
# > head(Immune_Signatures_list)
# $`adhesion molecules`
# [1] "ICAM1" "ICAM2" "ICAM3" "ICAM4" "ICAM5" "VCAM1"
# $chemokines
# [1] "CCL5"   "CCR5"   "CXCL11" "CXCL10" "CXCL9" 
# $`cytolytic marker`
# [1] "GNLY" "GZMA" "GZMB" "PRF1"
# $`IFNg signature`
# [1] "CXCL10"  "CXCL9"   "HLA-DRA" "IFNG"    "STAT1"   "IDO1"   
#' @param method 计算signature的方法
#' @returnType data.frame
#' @return 返回计算得到的signature矩阵
#'
#' @author ZGX
#
getSignatureScore <- function(inputArr=NULL, signatureList=NULL, method=c("geometric_mean", "median", "mean", "sum")){
  sig_score_list <- list()
  # 循环每一个signature
  for(i in 1:length(signatureList)){
    # 提取表达谱中与signature gene set交集的部分，如果没有则返回NA
    groupsTmp <- intersect(colnames(inputArr), signatureList[[i]])
    # 在屏幕中输出哪些基因是缺失的
    if(length(groupsTmp)<length(signatureList[[i]])){
      missing_genes <- setdiff(signatureList[[i]], colnames(inputArr))
      if(length(missing_genes)>0)
      print(paste("Warning!", missing_genes, "were not in the data matrix"))
    }
    # 如果有交集，则进行计算
    if(length(groupsTmp)>0){
      # 几何均数
      if(method[1]=="geometric_mean"){
        # The geometric mean is the nth root of n products or e to the mean log of x. 
        # Useful for describing non-normal, i.e., geometric distributions.
        # https://www.rdocumentation.org/packages/psych/versions/1.9.12.31/topics/geometric.mean
        # psych::geometric.mean
        sig_score_list[[i]] <- exp(rowMeans(log(as.matrix(log2(inputArr[, groupsTmp])))))
        # rowMeans(as.matrix(log2(inputArr[, groupsTmp]+1)))
      }
      # 中值
      if(method[1]=="median"){
        rowMedians <- function(inputArr){
          apply(inputArr, 1, median)
        }
        sig_score_list[[i]] <- rowMedians(as.matrix(inputArr[, groupsTmp]))
      }
      # 均值
      if(method[1]=="mean"){
        sig_score_list[[i]] <- rowMeans(as.matrix(inputArr[, groupsTmp]))
      }
      # 求和
      if(method[1]=="sum"){
        sig_score_list[[i]] <- rowSums(as.matrix(inputArr[, groupsTmp]))
      }
    }else{
      # 如果交集为空，则返回NA
      sig_score_list[[i]] <- rep(NA, dim(inputArr)[1])
    }
  }
  names(sig_score_list) <- names(signatureList)
  sig_score_arr <- as.data.frame(sig_score_list, check.names=FALSE)
  rownames(sig_score_arr) <- rownames(inputArr)
  return(sig_score_arr)
}


# getSignatureScore <- function(inputArr=NULL, signatureList=NULL, method=c("geometric_mean", "median", "mean", "sum")){
#   sig_score_list <- list()
#   if(method[1]=="geometric_mean"){
#     for(i in 1:length(signatureList)){
#       groupsTmp <- intersect(colnames(inputArr), signatureList[[i]])
#       if(length(groupsTmp)<length(signatureList[[i]])){
#         missing_genes <- setdiff(signatureList[[i]], colnames(inputArr))
#         if(length(missing_genes)>0)
#         print(paste("Warning!", missing_genes, "were not in the data matrix"))
#       }
#       if(length(groupsTmp)>0){
#         if(length(groupsTmp)<2){
#           sig_score_list[[i]] <- log2(inputArr[, groupsTmp]+1)
#         }else{
#           sig_score_list[[i]] <- rowMeans(log2(inputArr[, groupsTmp]+1))
#         }
#       }else{
#         sig_score_list[[i]] <- rep(NA, dim(inputArr)[1])
#       }
#     }d
#   }
#   names(sig_score_list) <- names(signatureList)
#   sig_score_arr <- as.data.frame(sig_score_list, check.names=FALSE)
#   return(sig_score_arr)
# }