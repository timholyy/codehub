#' @TODO 基于Monocle3和Seurat对象，对单细胞数据进行轨迹推断
#' @param seurat_obj Seurat对象，该数据需要经过数据过滤和标准化
#' @param outfile_prefix 输出图片路径的前缀，例如如果设置为"/pdf/monocle3_obj.pseudotime"，则输出的图片包括
# "/pdf/monocle3_obj.pseudotime.with_label.pdf"
# "/pdf/monocle3_obj.pseudotime.pdf"
#' @param cluster_col 细胞亚群的注释在哪一列，用于可视化时的颜色标记
#' @param downsample 向下抽样是每个组分抽多少，如果设为NULL，则不抽样
#' @param downsample_ident 向下抽样的分组是哪一列
#
#' @returnType CellDataSet Object
#' @return 
#
#' @author ZGX
#
trajectory_monocle3 <- function(seurat_obj=NULL, outfile_prefix=NULL, cluster_col="anno_final", downsample=3000, downsample_ident="main_final"){
  # We can convert the Seurat object to a CellDataSet object using the as.cell_data_set() function from SeuratWrappers 
  # and build the trajectories using Monocle 3.
  library(SeuratWrappers)
  library(Seurat)
  library(monocle3)
  library(SingleCellExperiment)
  library(VGAM)
  # 向下抽样
  if(!is.null(downsample)){
    print(paste("Downsampling data for class column", downsample_ident, "..."))
    print(paste("Downsamping each class to", downsample, "..."))
    # Set identity classes
    Idents(object = seurat_obj) <- downsample_ident
    seurat_obj <- subset(seurat_obj, downsample=downsample)
  }else{
    downsample_ident <- cluster_col
  }
  # 提取基因注释
  gene_annotation <- as.data.frame(rownames(seurat_obj@reductions[["pca"]]@feature.loadings), row.names = rownames(seurat_obj@reductions[["pca"]]@feature.loadings))
  colnames(gene_annotation) <- "gene_short_name"
  # 提取表达谱counts
  expression_matrix <- seurat_obj@assays$RNA@counts
  expression_matrix <- expression_matrix[rownames(seurat_obj@reductions[["pca"]]@feature.loadings), ]
  # 构建CellDataSet对象
  seurat_obj.cds <- new_cell_data_set(expression_data=expression_matrix, cell_metadata = seurat_obj@meta.data, gene_metadata = gene_annotation)
  # 设置随机种子确保可重复
  set.seed(42)
  # 重构partition数据，用于可视化UMAP
  recreate.partition <- c(rep(1, length(seurat_obj.cds@colData@rownames)))
  names(recreate.partition) <- seurat_obj.cds@colData@rownames
  recreate.partition <- as.factor(recreate.partition)
  seurat_obj.cds@clusters@listData[["UMAP"]][["partitions"]] <- recreate.partition
  # 提取亚群信息
  list_cluster <- seurat_obj@meta.data[[downsample_ident]]
  names(list_cluster) <- seurat_obj@assays[["RNA"]]@data@Dimnames[[2]]
  seurat_obj.cds@clusters@listData[["UMAP"]][["clusters"]] <- list_cluster
  ### Could be a space-holder, but essentially fills out louvain parameters
  seurat_obj.cds@clusters@listData[["UMAP"]][["louvain_res"]] <- "NA"
  # 定义UMAP坐标
  reducedDims(seurat_obj.cds)[["UMAP"]] <- seurat_obj@reductions[["umap"]]@cell.embeddings
  # 定义feature loading for downstream module analysis
  seurat_obj.cds@preprocess_aux$gene_loadings <- seurat_obj@reductions[["pca"]]@feature.loadings[,1:20]
  # Learn graph, this step usually takes a significant period of time for larger samples
  seurat_obj.cds <- learn_graph(seurat_obj.cds, use_partition = TRUE)
  seurat_obj.cds <- cluster_cells(cds = seurat_obj.cds, reduction_method = "UMAP")
  # 输出可视化结果
  if(!is.null(outfile_prefix)){
    pdf(paste0(outfile_prefix, ".with_label.pdf"))
    print(plot_cells(seurat_obj.cds, reduction_method = "UMAP", label_groups_by_cluster=FALSE,  color_cells_by = cluster_col, label_principal_points = TRUE))
    dev.off()
    pdf(paste0(outfile_prefix, ".pdf"))
    print(plot_cells(seurat_obj.cds, reduction_method = "UMAP", label_groups_by_cluster=FALSE,  color_cells_by = cluster_col, label_principal_points = FALSE))
      # scale_color_manual(breaks=as.character(TgCluster[,"anno_method"]),
      #                    values=as.character(TgCluster$Color),name="") +
      # theme(legend.position = "right",legend.title = element_blank())
    dev.off()
  }
  return(seurat_obj.cds)
}

