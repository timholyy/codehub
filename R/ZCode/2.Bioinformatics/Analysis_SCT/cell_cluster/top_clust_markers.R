#' @TODO 提取每个cluster独有的显著上调的基因
#' @param clust_markers 差异表达矩阵，来源于FindAllMarkers函数
#' @param exprs_perc1 pct1阈值，代表在特定cluster中多少比例的细胞表达该基因
#' @param exprs_perc2 pct2阈值，代表在其他cluster中多少比例的细胞表达该基因
#' @returnType data.frame
#' @return 每个cluster的上调基因(top)
#
#' @author ZGX
# 
top_clust_markers <- function(clust_markers=NULL, exprs_perc1=0.5,  exprs_perc2=0.5, top_num=10){
  # 基于阈值提取
  pct_idx1 <- which(clust_markers$pct.1>exprs_perc1)
  pct_idx2 <- which(clust_markers$pct.2<exprs_perc2)
  up_idx <- which(clust_markers$avg_log2FC>0)
  padj_idx <- which(clust_markers$p_val_adj<0.05)
  ex_idx <- Reduce("intersect", list(pct_idx1, pct_idx2, padj_idx, up_idx))
  clust_markers <- clust_markers[ex_idx, ]
  # 基于cluster区分各个亚群的marker矩阵
  clust_markers_list <- split(clust_markers, f=clust_markers[,"cluster"])
  # 提取top_num个基因
  clust_markers_list <- lapply(clust_markers_list, function(x, top_number=top_num){
    res <- x[order(x[,"avg_log2FC"], decreasing=TRUE), ]
    top_number <- min(c(dim(res)[1], top_number))
    res <- res[1:top_number, ]
    return(res)
  })
  # 合并结果
  clust_markers <- Reduce("rbind", clust_markers_list)
  return(clust_markers)
}