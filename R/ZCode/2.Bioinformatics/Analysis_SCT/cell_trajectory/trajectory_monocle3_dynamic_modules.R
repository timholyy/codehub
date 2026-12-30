#' @TODO 基于Monocle3和Seurat对象，对单细胞数据进行轨迹推断
#' @param monocle3_obj CellDataSet对象，cell_trajectory_monocle3的返回值，并且需要进行order_cells排序
#' @param anno_col 细胞亚群的注释在哪一列，用于可视化时的颜色标记
#' @param outdir 输出图片目录，例如如果设置为"/yourpath/pdf/"
#' @param interest_genes 感兴趣的基因，用于可视化（plot_genes_in_pseudotime）
#
#' @returnType list
#' @return 
#
#' @author ZGX
#
trajectory_monocle3_dynamic_modules <- function(monocle3_obj=NULL, anno_col=NULL, outdir=NULL, interest_genes=NULL){
  library(monocle3)
  # 计算动态改变的基因和模块
  pr_graph_test_res <- graph_test(monocle3_obj, neighbor_graph="knn", cores=24)
  pr_deg_ids <- row.names(subset(pr_graph_test_res, q_value < 0.05))
  gene_module_df <- find_gene_modules(monocle3_obj[pr_deg_ids,], resolution=0.2)
  # 合并基因表达和模块
  cell_group_df <- tibble::tibble(cell=rownames(colData(monocle3_obj)), cell_group=colData(monocle3_obj)[, anno_col])
  agg_mat <- aggregate_gene_expression(monocle3_obj, gene_module_df, cell_group_df)
  rownames(agg_mat) <- paste0("Module", rownames(agg_mat))
  # 构建模块矩阵
  module_anno_df <- as.data.frame(gene_module_df)[, c("module", "supermodule")]
  module_anno_df[,"module"] <- paste0("Module", module_anno_df[,"module"])
  module_anno_df[,"supermodule"] <- paste0("SM", module_anno_df[,"supermodule"])
  module_anno_df <- unique(module_anno_df)
  rownames(module_anno_df) <- module_anno_df[,"module"]
  module_anno_df <- module_anno_df[, -1, drop=FALSE]
  # 返回
  module_res_monocle3 <- list(agg_mat=agg_mat, module_anno_df=module_anno_df, gene_module_df=gene_module_df, cell_group_df=cell_group_df)

  # 输出结果
  if(!is.null(outdir)){
    library(pheatmap)
    # 输出模块热图
    # annotation_row_df <- unique(as.data.frame(gene_module_df)[, c("module", "supermodule")])
    # rownames(annotation_row_df) <- paste0("Module ", annotation_row_df[, "module"])
    # gene_module_df[, "supermodule"] <- paste0("supermodule", annotation_row_df[, "module"])
    pdf(paste0(outdir, "monocle3_obj.", anno_col, ".module.heatmap.pdf"))
    print(pheatmap(agg_mat, annotation_row = module_anno_df, cluster_rows=TRUE, cluster_cols=TRUE, scale="column", clustering_method="ward.D2", fontsize=6))
    dev.off()

    if(!is.null(interest_genes)){
      # 过滤，提取共有的基因
      library(tidyr)
      library(dplyr)
      library(ggplot2)
      # interest_genes <- gsub(".*\\.", "", colnames(agg_mat))
      # 对于每一个细胞亚群，输出interest_genes在其中的表达时序(plot_genes_in_pseudotime)
      for(cell_type in colnames(agg_mat)){
        print(paste("Running for", cell_type, "..."))
        monocle3_obj_sub <- monocle3_obj[rowData(monocle3_obj)$gene_short_name %in% interest_genes, colData(monocle3_obj)[, anno_col] %in% cell_type]
        ggobj <- plot_genes_in_pseudotime(monocle3_obj_sub, color_cells_by = "pseudotime", min_expr=0.5)
        ggsave(filename=paste0(outdir, "marker_genes.", cell_type, ".pseudotime.pdf"), plot=ggobj)
      }
      # 合并全部亚群并向下抽样，输出interest_genes在其中的表达时序(plot_genes_in_pseudotime)
      monocle3_obj_sub <- monocle3_obj[rowData(monocle3_obj)$gene_short_name %in% interest_genes, ]
      ggobj <- plot_genes_in_pseudotime(monocle3_obj_sub, color_cells_by = anno_col, min_expr=0.5)
      ggsave(filename=paste0(outdir, "marker_genes.all_cells.pseudotime.pdf"), plot=ggobj)
    }
  }
  return(module_res_monocle3)
}
