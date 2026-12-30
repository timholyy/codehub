#' @TODO 根据基础统计信息绘制统计图
#' @param seurat_object 输入seurat对象
#' @param outfile_prefix 统计结果输出路径前缀
#' @param group.by 基于哪些因素分组，meta.data的列名，默认“orig.ident”
#' @param col 绘图所用颜色
#' @return NULL
seurat_plot_qc <- function(seurat_object = NULL, outfile_prefix = NULL, col = color_fun3, group.by = "orig.ident") {
    mkdir(dirname(outfile_prefix))
    library(Seurat)
    library(ggplot2)
    library(patchwork)
    # 绘制QC metrics统计信息 -- 各个指标的小提琴图
    print("Ploting features for quality control ...")
    outfile_tmp <- paste0(outfile_prefix, ".metrics.VlnPlot.pdf")
    metrics_shown <- c("nFeature_RNA", "nCount_RNA", "percent.mito", "percent.HB")
    ggobj <- VlnPlot(seurat_object, features = metrics_shown, pt.size = 0, log = FALSE, ncol = 4, cols = col, group.by = group.by)
    ggsave(filename = outfile_tmp, plot = ggobj, width = 12, height = 4)

    # 绘制QC metrics散点图 -- feature1是X轴,feature2是Y轴
    outfile_tmp <- paste0(outfile_prefix, ".metrics.FeatureScatter.pdf")
    p1 <- FeatureScatter(seurat_object, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", cols = col, group.by = group.by)
    p2 <- FeatureScatter(seurat_object, feature1 = "nCount_RNA", feature2 = "percent.mito", cols = col, group.by = group.by)
    p3 <- FeatureScatter(seurat_object, feature1 = "nCount_RNA", feature2 = "percent.HB", cols = col, group.by = group.by)
    p4 <- FeatureScatter(seurat_object, feature1 = "nFeature_RNA", feature2 = "percent.mito", cols = col, group.by = group.by)
    p5 <- FeatureScatter(seurat_object, feature1 = "nFeature_RNA", feature2 = "percent.HB", cols = col, group.by = group.by)
    p6 <- FeatureScatter(seurat_object, feature1 = "percent.mito", feature2 = "percent.HB", cols = col, group.by = group.by)
    ggobj <- p1 + p2 + p3 + p4 + p5 + p6 + plot_layout(nrow = 2, guides = "collect") & theme(legend.position = "bottom")
    ggsave(filename = outfile_tmp, plot = ggobj, width = 10.5, height = 7)
    return(NULL)
}