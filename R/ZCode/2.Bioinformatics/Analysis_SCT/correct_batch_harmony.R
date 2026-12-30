#' @TODO 基于harmony对单细胞数据进行批次校正
#' @param seurat_object Seurat对象，可由seurat_normalize得到
#' @param outfile 输出文件路径
#' @param correct_var 校正哪些因素，meta.data的列名，例如c("dataset", "donor", "batch_id")
#' @param cluster_cols 单细胞的颜色
#' @returnType Seurat Object
#' @return 
# 1. 基于harmony进行批次校正后的Seurat Object
#'
#' @author ZGX
#
correct_batch_harmony <- function(seurat_object=NULL, outfile=NULL, correct_var=NULL, cluster_cols=cluster_cols_sc1, width = 7, height =7){
    library(harmony)
    library(Seurat)
    library(ggplot2)
    seurat_clust_harmony <- RunHarmony(seurat_object, group.by.vars=correct_var, reduction = "pca", plot_convergence = TRUE)
    seurat_clust_harmony <- RunUMAP(seurat_clust_harmony, reduction = "harmony", dims = 1:20)
    # 检查批次效应
    ggobj_split <- DimPlot(seurat_clust_harmony, label = TRUE, cols =cluster_cols, group.by = correct_var)
    ggsave(filename=outfile, plot=ggobj_split, width = width, height = height)
    return(seurat_clust_harmony)
}

#  max.iter.harmony = 10,
#        max.iter.cluster = 20,