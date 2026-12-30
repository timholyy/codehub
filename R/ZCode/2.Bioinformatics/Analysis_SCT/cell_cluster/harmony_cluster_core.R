# #' @TODO 基于harmony对细胞进行分群，并输出分群结果。请使用seurat_cluster.R
# #' @param seurat_object Seurat对象，可由seurat_normalize得到
# #' @param outfile_prefix 输出文件前缀
# #' @param resolution 聚类的分辨率
# #' @param correct_var 校正哪些因素，meta.data的列名，例如c("dataset", "donor", "batch_id")
# #' @param split.by 是否基于特定属性将seurat分割绘制feature plot，例如split.by="orig.ident"
# #' @param cluster_cols 单细胞聚类分群的颜色
# #' @returnType list
# #' @return 
# # 1. 带有分群信息的Seurat Object
# # 2. 每一个cluster的marker genes
# # 注意，聚类结果存储于Seurat对象的meta.data中，可通过如下命令查到：
# # names(res_list$seurat_obj_clust@meta.data)
# # > names(seurat_obj_clust@meta.data)
# #  [1] "orig.ident"          "nCount_RNA"          "nFeature_RNA"       
# #  [4] "percent.mito"        "percent.HB"          "exprs_HBB"          
# #  [7] "exprs_HBA2"          "RNA_snn_res.0.1" 
# # 例如，"RNA_snn_res.0.1"就是以0.1分辨率得到的结果了
# #'
# #' @author ZGX
# #
# harmony_cluster_core <- function(seurat_object=NULL, outfile_prefix=NULL, resolution=0.1, correct_var=NULL, split.by = NULL, cluster_cols=cluster_cols_sc1){
#   library(Seurat)
#   library(harmony)
#   library(ggplot2)
#   seurat_clust_harmony <- RunHarmony(seurat_object, group.by.vars=correct_var, reduction = "pca", plot_convergence = TRUE)
#   seurat_clust_harmony <- RunUMAP(seurat_clust_harmony, reduction = "harmony", dims = 1:20)
#   # seurat_clust_harmony <- RunTSNE(seurat_clust_harmony, reduction = "harmony", dims = 1:20)
#   seurat_clust_harmony <- FindNeighbors(seurat_clust_harmony, reduction = "harmony", dims = 1:20)
#   seurat_clust_harmony <- FindClusters(seurat_clust_harmony, resolution=resolution, algorithm = 1)
#   # 输出聚类结果 -- 合并全部样本
#   outfile_tmp <- paste0(outfile_prefix, ".cluster.pdf")
#   ggobj <- DimPlot(seurat_clust_harmony, label = TRUE, cols =cluster_cols)
#   ggsave(filename=outfile_tmp, plot=ggobj, width = 7, height =7)
#   # 输出聚类结果 -- 分割输出
#   if(!is.null(split.by)){
#     grp_num <- length(table(seurat_object[[split.by]]))
#     outfile_tmp <- paste0(outfile_prefix, ".cluster_split.pdf")
#     ggobj_split <- DimPlot(seurat_clust_harmony, label = TRUE, cols =cluster_cols, split.by = split.by)
#     ggsave(filename=outfile_tmp, plot=ggobj_split, width = 7*grp_num, height =7)
#   }
#   # features = c("scrublet_doublet_scores","percent.HB","percent.mito"),
#   clust_markers <- FindAllMarkers(seurat_clust_harmony, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25)
#   # write.csv(clust_markers, file="Allsamples_cutoff_raw_seurat_marker.csv")
#   res_list <- list(seurat_obj_clust=seurat_clust_harmony, clust_markers=clust_markers)
#   return(res_list)
# }