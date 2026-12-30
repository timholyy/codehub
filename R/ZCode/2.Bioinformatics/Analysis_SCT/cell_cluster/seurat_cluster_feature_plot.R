#' @TODO feature plot，即基于UMAP等可视化方法，输出感兴趣基因或特征在每一个细胞中的表达
#' @param seurat_object Seurat对象，可由seurat_normalize得到
#' @param outfile 输出文件路径
#' @param features 感兴趣的特征，例如，features=c("percent.mito", "NT5E")
#' @param cols 点的颜色
#' @param split.by 是否基于特定属性将seurat分割绘制feature plot，例如split.by="orig.ident"
#' @returnType NULL
#' @return
#'
#' @author ZGX
seurat_cluster_feature_plot <- function(seurat_object=NULL, outfile=NULL, features=NULL, cols = c("gray","orange","red"), split.by="orig.ident", width=7, height=7){
  library(Seurat)
  library(ggplot2)
  # outfile <- paste0(outfile_prefix, ".cluster_FeaturePlot.pdf")
  ggobj_FeaturePlot <- NA
  # grp_num <- 1
  if(is.null(split.by)){
    # slot = 'data', assay=?
  #   data <- FetchData(
  #   object = object,
  #   vars = c(dims, 'ident', features),
  #   cells = cells,
  #   slot = slot
  # )
    ggobj_FeaturePlot <- FeaturePlot(seurat_object, features = features, order=TRUE, cols=cols)
  }else{
    # grp_num <- length(table(seurat_object[[split.by]]))
    ggobj_FeaturePlot <- FeaturePlot(seurat_object, features = features, split.by = split.by, order=TRUE, cols=cols)
  }
  ggsave(filename=outfile, plot=ggobj_FeaturePlot, width = width, height = height)
  # outfile_tmp <- paste0(outfile_prefix, ".cluster_RidgePlot.pdf")
  # ggobj_RidgePlot <- RidgePlot(seurat_obj, features = features, ncol = 2, group.by = "orig.ident")
  # ggsave(filename=outfile_tmp, plot=ggobj_FeaturePlot, width = 8, height = 12)
}