#' @TODO Seurat数据可视化
#' @param seurat_object Seurat对象
#' @param outfile_prefix 输出路径前缀
#' @param npc 选择的主成分数，默认20
#' @param col 绘图所用颜色
#' @param reduction 可视化的降维方法，默认'pca'，可选'harmony'等
#' @param group.by 基于哪些因素分组，meta.data的列名，例如c("dataset", "donor", "batch_id")
#' @returnType Seurat Object
#' @return
#
#' @author CY
#
seurat_umap_tsne <- function(seurat_object = NULL, outfile_prefix = NULL, npc = 20, col = color_fun3, reduction = "pca", group.by = "orig.ident", run_tsne = FALSE) {
    mkdir(dirname(outfile_prefix))
    library(Seurat)
    library(ggplot2)
    seurat_object <- RunUMAP(object = seurat_object, dims = 1:npc, verbose = FALSE, reduction = reduction)
    ggobj <- DimPlot(seurat_object, group.by = group.by, reduction = "umap", cols = col)
    ggsave(filename = paste0(outfile_prefix, ".", reduction, "_umap_DimPlot.pdf"), plot = ggobj, width = 6, height = 5)
    if (run_tsne) {
        seurat_object <- RunTSNE(object = seurat_object, dims = 1:npc, reduction = reduction)
        ggobj <- DimPlot(seurat_object, group.by = group.by, reduction = "tsne", cols = col)
        ggsave(filename = paste0(outfile_prefix, ".", reduction, "_tsne_DimPlot.pdf"), plot = ggobj, width = 6, height = 5)
    }
    return(seurat_object)
}