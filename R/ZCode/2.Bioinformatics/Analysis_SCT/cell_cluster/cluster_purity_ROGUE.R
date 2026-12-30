#' @TODO 利用ROGUE评估细胞亚群的纯度
#' @param seurat_clust_obj 经过完全处理的 Seurat 对象，注意，需要是经过聚类的对象
#' @param cluster_col 使用哪一列作为类标签
#' @param sample_col 使用哪一列作为样本标签
#' @returnType list
#' @return 
# rogue.total 以输入的seurat对象的所有细胞作为整体，进行细胞亚群纯度评估
# rogue.across 以细胞亚群为单位，进行细胞亚群纯度评估
# rogue.each 以每一个样本的每一个亚群为单位，进行细胞亚群纯度评估
#
#' @author ZGX
#
cluster_purity_ROGUE <- function(seurat_clust_obj=NULL, cluster_col=NULL, sample_col=NULL, gene_selection="vst", cal.total=FALSE){
  # 导入依赖
  library(ROGUE)
  library(tibble)
  # 提取数据
  metadata <- seurat_clust_obj@meta.data
  expr_raw <- (seurat_clust_obj$RNA@counts)
  expr_filter <- expr_raw
  # 提取variable genes
  if(gene_selection=="vst"){
    expr_filter <- expr_raw[which(seurat_clust_obj$RNA@meta.features$vst.variable), ]
  }
  # expr_filter <- matr.filter(expr=expr_raw, min.cells = 10, min.genes = 10)
  # 以每一个样本的每一个亚群为单位，进行细胞亚群纯度评估
  rogue.each <- rogue(expr_filter, labels = metadata[, cluster_col], samples = metadata[, sample_col], platform = "UMI", span = 0.6)
  # 以细胞亚群为单位，进行细胞亚群纯度评估
  rogue.across <- rogue(expr_filter, labels = metadata[, cluster_col], samples = rep(1, dim(metadata)[1]), platform = "UMI", span = 0.6)
  if(cal.total){
    # 基于S-E model评估基因表达的变异程度，提取variable genes
    ent.res <- SE_fun(expr_filter)
    # SEplot(ent.res)
    # 以输入的seurat对象的所有细胞作为整体，进行细胞亚群纯度评估
    rogue.total <- CalculateRogue(ent.res, platform = "UMI")
    res_list <- list(rogue.total=rogue.total, rogue.across=rogue.across, rogue.each=rogue.each)
  }else{
    res_list <- list(rogue.across=rogue.across, rogue.each=rogue.each)
  }
  return(res_list)
}