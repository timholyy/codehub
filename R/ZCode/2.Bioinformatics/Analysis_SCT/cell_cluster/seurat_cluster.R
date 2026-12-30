#' @TODO 基于Seurat对细胞进行分群，并输出分群结果
#' @param seurat_object Seurat对象，可由seurat_normalize得到
#' @param outfile_prefix 输出文件前缀
#' @param res_space 聚类的分辨率，数值型向量，例如c(0.1, 0.2, 0.3)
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
seurat_cluster <- function(seurat_object=NULL, outfile_prefix=NULL, res_space=0.1, split.by="orig.ident", harmony=TRUE, cluster_cols=cluster_cols_sc1){
  library(Seurat)
  library(ggplot2)
  # 提取输入数据的metadata
  metadata_raw <- as.data.frame(seurat_object@meta.data)
  # list <- list()
  clust_markers_list <- list()
  for(res in res_space){
    print("# ============================================================================")
    print("# ============================================================================")
    print(paste("Running for resolution of", res))
    print("# ============================================================================")
    print("# ============================================================================")
    res_name <- paste0("res.",res)
    outfile_prefix_tmp <- paste(outfile_prefix, res_name, sep=".")
    # 细胞分群
    if(harmony){
      print("Clustering with reduction-harmony ...")
      seurat_cluster_res_list <- seurat_cluster_core(seurat_object=seurat_object, outfile_prefix=outfile_prefix_tmp, resolution=res, reduction = "harmony", split.by=split.by, cluster_cols=cluster_cols_sc1)
    }else{
      print("Clustering with reduction-pca ...")
      seurat_cluster_res_list <- seurat_cluster_core(seurat_object=seurat_object, outfile_prefix=outfile_prefix_tmp, resolution=res, reduction = "pca", split.by=split.by, cluster_cols=cluster_cols_sc1)
    }
    # 存储marker gene
    clust_markers_list[[res_name]] <- seurat_cluster_res_list$clust_markers
    # 合并metadata
    metadata_df <- as.data.frame(seurat_cluster_res_list$seurat_obj_clust@meta.data)
    add_columns <- colnames(metadata_df)[grep(res_name, colnames(metadata_df))]
    # metadata_df <- cbind(metadata_df_raw, metadata_df[rownames(metadata_df_raw), add_columns])
    metadata_raw[, add_columns] <- metadata_df[rownames(metadata_raw), add_columns]
    # seurat_obj_cell_anno@meta.data <- metadata_raw
  }
  seurat_object <- seurat_cluster_res_list$seurat_obj_clust
  seurat_object@meta.data <- metadata_raw
  res_list <- list(seurat_obj_clust=seurat_object, clust_markers_list=clust_markers_list)
  return(res_list)
}
