#' 干性指数预测
#' @importFrom stats cor
#' @param exp 表达谱数据框
#' @param fnsig 特征数据框
#' @return 干性指数评估结果矩阵
do_si_predict <- function(exp = NULL, fnsig) {
  gene <- intersect(rownames(exp), rownames(fnsig))
  if (length(gene) == 0) {
    stop('no common genes.')
  }
  exp <- exp[gene, ]
  fnsig <- data.frame(sig = fnsig[gene, ], row.names = gene)
  # Score via Spearman correlation
  si <- apply( exp, 2, function(z) {cor( z, fnsig, method = "spearman", use = "complete.obs" )} )
  # Scale the scores to be between 0 and 1
  si <- si - min(si)
  si <- si / max(si)
  return(cbind(si))
}
# load("/Pub/Users/cuiye/database/mRNAsi_model/fnsig.rda")
