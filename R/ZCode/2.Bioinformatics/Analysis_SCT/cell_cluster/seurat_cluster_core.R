#' @TODO 基于Seurat对细胞进行分群，并输出分群结果。请使用seurat_cluster.R
#' @param seurat_object Seurat对象，可由seurat_normalize得到
#' @param outfile_prefix 输出文件前缀
#' @param resolution 聚类的分辨率
#' @param split.by 是否基于特定属性将seurat分割绘制feature plot，例如split.by="orig.ident"
#' @param cluster_cols 单细胞聚类分群的颜色
#' @returnType list
#' @return 
# 1. 带有分群信息的Seurat Object
# 2. 每一个cluster的marker genes
# 注意，聚类结果存储于Seurat对象的meta.data中，可通过如下命令查到：
# names(res_list$seurat_obj_clust@meta.data)
# > names(seurat_obj_clust@meta.data)
#  [1] "orig.ident"          "nCount_RNA"          "nFeature_RNA"       
#  [4] "percent.mito"        "percent.HB"          "exprs_HBB"          
#  [7] "exprs_HBA2"          "RNA_snn_res.0.1" 
# 例如，"RNA_snn_res.0.1"就是以0.1分辨率得到的结果了
#'
#' @author ZGX
#
seurat_cluster_core <- function(seurat_object=NULL, outfile_prefix=NULL, resolution=0.1, reduction = "pca", split.by="orig.ident", cluster_cols=cluster_cols_sc1){
  library(Seurat)
  library(ggplot2)
  # 聚类
  seurat_obj_slot <- FindNeighbors(seurat_object, dims = 1:20, verbose = FALSE, reduction=reduction)
  #  When running on a ‘Seurat’ object, returns fills the ‘graphs’
  #      slot; names of graphs can be found with ‘Filter(function(x)
  #      inherits(object[[x]], "Graph"), names(object))’
  seurat_obj_clust <- FindClusters(seurat_obj_slot, resolution=resolution)
  #  Returns a Seurat object where the idents have been updated with
  #      new cluster info; latest clustering results will be stored in
  #      object metadata under 'seurat_clusters'. Note that
  #      'seurat_clusters' will be overwritten everytime FindClusters is
  #      run
  # 判断颜色编码是否足够
  cell_cluster_num <- length(unique(seurat_obj_clust@meta.data[, paste0("RNA_snn_res.", resolution)]))
  if(length(cluster_cols) < cell_cluster_num){
    cluster_cols <- getColor_palette(pal_custom="jimmy", col_num=cell_cluster_num, pal_name=NULL)
  }
  # 输出聚类结果 -- 合并全部样本
  outfile_tmp <- paste0(outfile_prefix, ".cluster.pdf")
  ggobj <- DimPlot(seurat_obj_clust, label = TRUE, cols =cluster_cols)
  ggsave(filename=outfile_tmp, plot=ggobj, width = 7, height =7)
  # 输出聚类结果 -- 分割输出
  if(!is.null(split.by)){
    grp_num <- length(table(seurat_object[[split.by]]))
    outfile_tmp <- paste0(outfile_prefix, ".cluster_split.pdf")
    ggobj_split <- DimPlot(seurat_obj_clust, label = TRUE, cols =cluster_cols, split.by = split.by)
    ggsave(filename=outfile_tmp, plot=ggobj_split, width = 7*grp_num, height =7)
  }
  # features = c("scrublet_doublet_scores","percent.HB","percent.mito"), 
  clust_markers <- FindAllMarkers(seurat_obj_clust, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25)
  # write.csv(clust_markers, file="Allsamples_cutoff_raw_seurat_marker.csv")
  res_list <- list(seurat_obj_clust=seurat_obj_clust, clust_markers=clust_markers)
  return(res_list)
}
# 'avg_logFC': log fold-chage of the average expression between
# the two groups. Positive values indicate that the gene is
# more highly expressed in the first group

# 'pct.1': The percentage of cells where the gene is detected
# in the first group

# 'pct.2': The percentage of cells where the gene is detected
# in the second group

# 'p_val_adj': Adjusted p-value, based on bonferroni correction
# using all genes in the dataset
