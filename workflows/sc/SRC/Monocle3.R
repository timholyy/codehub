options(bitmapType='cairo')
library("optparse")
option_list <- list(
  make_option(c("-i", "--rds"), help="亚群细分并添加标签后的rds对象"),
  make_option(c("-s", "--select_clusters"), help="选择部分亚群进行分析"),
  make_option(c("-o", "--output"), help="输出结果保存的路径", default = "./Trajectory_analysis_Monocle3"),
  make_option(c("-p", "--preprocess_method"), help="数据预处理时的initial dimension method", default = "PCA"),
  make_option(c("-t", "--norm_method"), help="数据标准化方法", default = "log"),
  make_option(c("-d", "--num_dim"), help="数据预处理时设置PCs的数目", default = 50),
  make_option(c("-k", "--k_nearest_neighbor_cluster_cells"), help="细胞聚类时为louvain/leiden聚类创建k个最近邻图时使用的最近邻整数", default = 20),
  make_option(c("-c", "--cluster_method"), help="聚类方法", default = "leiden"),
  make_option(c("-f", "--resolution_cluster_cells"), help="细胞聚类时的分辨率", default = 0.001),
  make_option(c("-u", "--use_partition"), help="选择FALSE，学习轨迹时将跨所有的分区；选择TRUE，学习轨迹时各个分区独立", default = TRUE),
  make_option(c("-r", "--root"), help="指定细胞最初的起源", default = "test"),
  make_option(c("-n", "--k_nearest_neighbor_find_gene_modules"), help="find_gene_modules时为Louvain聚类创建k个最近邻图时使用的最近邻整数", default = 20),
  make_option(c("-e", "--resolution_find_gene_modules"), help="find_gene_modules时的分辨率", default = c(10^seq(-6,-1))),
  make_option(c("-a", "--analysis_object"), help="选择是否要用seurat聚类结果替换Monocle3的聚类结果，默认替换", default = "seurat"),
  make_option(c("-l", "--cell_size"), help="绘图时设置细胞的大小尺寸", default = 0.8),
  make_option(c("-b", "--group_label_size"), help="绘图时设置细胞类型标签的大小尺寸", default = 3.5),
  make_option(c("-z", "--graph_label_size"), help="绘图时设置叶片和分支点标签的大小尺寸", default = 2),
  make_option(c("-j", "--trajectory_graph_segment_size"), help="绘图时设置轨迹线的粗细", default = 0.3),
  make_option(c("-m", "--omics"),help='scRNA data or spatial data,can use scRNA or Spatial',default="scRNA")
)
opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)
if(is.null(opt$rds)){
  print_help(opt_parser)
  stop("请输入Seurat对象！", call.=TRUE)
}
if(!file.exists(opt$output)){
  dir.create(opt$output,recursive = T)
}

run_monocle3 <- function(seurat_obj = seurat_obj, select_clusters = select_clusters,
                         output_path = output_path,
                         preprocess_method = preprocess_method, norm_method = norm_method,
                         num_dim = num_dim,
                         k_cluster_cells = k_cluster_cells,
                         cluster_method = cluster_method,
                         resolution_cluster_cells = resolution_cluster_cells,
                         use_partition = use_partition,
                         root = root,
                         k_find_gene_modules = k_find_gene_modules,
                         resolution_find_gene_modules = resolution_find_gene_modules,
                         analysis_object = analysis_object,
                         cell_size = cell_size,
                         group_label_size = group_label_size,
                         graph_label_size = graph_label_size,
                         trajectory_graph_segment_size = trajectory_graph_segment_size,
                         omics = omics ){
  
  num_dim <- as.numeric(num_dim)
  k_cluster_cells <- as.numeric(k_cluster_cells)
  resolution_cluster_cells <- as.numeric(resolution_cluster_cells)
  cell_size <- as.numeric(cell_size)
  group_label_size <- as.numeric(group_label_size)
  graph_label_size <- as.numeric(graph_label_size)
  trajectory_graph_segment_size <- as.numeric(trajectory_graph_segment_size)

  cat("load packages...\n")
  library(Seurat)
  library(monocle3)
  library(tidyverse)
  library(patchwork)
  library(ggplot2)
  library(pheatmap)
  library(htmlwidgets)
  library(plotly)
  library(ComplexHeatmap)
  library(gplots)
  #library(RColorBrewer)
  library(circlize)
  source("/PERSONALBIO/work/singlecell/s00/software/script/1.source/color/color.R")
  colour=colorls$"NPG"
  #colour=c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#F08080","#1E90FF","#7CFC00","#FFFF00",  
  #         "#808000","#FF00FF","#FA8072","#7B68EE","#9400D3","#800080","#A0522D","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
  #         "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0","#EE82EE",
  #         "#FF6347","#6A5ACD","#9932CC","#8B008B","#8B4513","#DEB887")

  ##########load the Seurat data into Monocle 3##########
  cat("load Seurat data...\n")
  scRNAsub <- readRDS(seurat_obj)
  if(omics=="Spatial"){
    SpatialDimPlot <- SpatialDimPlot(scRNAsub, label = TRUE, label.size = 3)
    ggsave(paste0(output_path,"/SpatialDimPlot.png"), SpatialDimPlot)
    while(!is.null(dev.list()))dev.off()
    ggsave(paste0(output_path,"/SpatialDimPlot.pdf"), SpatialDimPlot)
    while(!is.null(dev.list()))dev.off()
  }

  #####Select subgroups for analysis#####
  if(is.null(select_clusters)==F){
    select_clusters <- unlist(strsplit(select_clusters,split=","))
    flag <- tryCatch({
      select_clusters_2 <- as.numeric(select_clusters)
    }, warning = function(w){
      "warning"
    })
    if(flag[1]=="warning"){
      select_clusters_2 <- select_clusters
    }
    if(is.numeric(select_clusters_2[1])==T){
      scRNAsub <- scRNAsub[,scRNAsub@meta.data$seurat_clusters %in% select_clusters_2]
    }
    if(is.numeric(select_clusters_2[1])==F){
      scRNAsub <- scRNAsub[,Idents(scRNAsub) %in% select_clusters_2]
    }
  }
  if(omics=="scRNA"){
    expression_matrix <- GetAssayData(scRNAsub, assay = 'RNA', slot = 'counts')
  }
  if(omics=="Spatial"){
    expression_matrix <- as.matrix(scRNAsub@assays$Spatial@counts)
  }
  cell_metadata <- scRNAsub@meta.data
  gene_annotation <- data.frame(gene_short_name = rownames(expression_matrix))
  rownames(gene_annotation) <- rownames(expression_matrix)
  cds <- new_cell_data_set(as(expression_matrix, "sparseMatrix"),
                           cell_metadata = cell_metadata,
                           gene_metadata = gene_annotation)
  cat("load Seurat data into Monocle 3 finished!\n")
  cat("Monocle 3 analysis start...\n")

  #####自动设置后续分组绘图时图像的尺寸#####
  cluster_amount <- length(unique(scRNAsub$seurat_clusters))
  if(cluster_amount <=5){
	  width_cluster=cluster_amount*3
	  height_cluster=4
	  nrow_cluster=1
	}else if(cluster_amount >5 && cluster_amount <=10){
	  width_cluster=15
	  height_cluster=8
	  nrow_cluster=2
	}else if(cluster_amount >10 && cluster_amount <=20){
	  nrow_cluster=3
	  width_cluster=15
	  height_cluster=12
	}else if(cluster_amount >20 && cluster_amount <=30){
	  nrow_cluster=4
	  width_cluster=15
	  height_cluster=16
	}else{
	  nrow_cluster=5
	  width_cluster=15
	  height_cluster=20
	}
  celltype_amount <- length(unique(scRNAsub$celltype))
  if(celltype_amount <=5){
	  width_celltype=celltype_amount*3
	  height_celltype=4
	  nrow_celltype=1
	}else if(celltype_amount >5 && celltype_amount <=10){
	  width_celltype=15
	  height_celltype=8
	  nrow_celltype=2
	}else if(celltype_amount >10 && celltype_amount <=20){
	  nrow_celltype=3
	  width_celltype=15
	  height_celltype=12
	}else if(celltype_amount >20 && celltype_amount <=30){
	  nrow_celltype=4
	  width_celltype=15
	  height_celltype=16
	}else{
	  nrow_celltype=5
	  width_celltype=15
	  height_celltype=20
	}
  sample_amount <- length(unique(scRNAsub$sample))
  if(sample_amount <=5){
	  width_sample=sample_amount*3
	  height_sample=4
	  nrow_sample=1
	}else if(sample_amount >5 && sample_amount <=10){
	  width_sample=15
	  height_sample=8
	  nrow_sample=2
	}else if(sample_amount >10 && sample_amount <=20){
	  nrow_sample=3
	  width_sample=15
	  height_sample=12
	}else if(sample_amount >20 && sample_amount <=30){
	  nrow_sample=4
	  width_sample=15
	  height_sample=16
	}else{
	  nrow_sample=5
	  width_sample=15
	  height_sample=20
	}
  group_amount <- length(unique(scRNAsub$group))
  if(group_amount <=5){
	  width_group=group_amount*3
	  height_group=4
	  nrow_group=1
	}else if(group_amount >5 && group_amount <=10){
	  width_group=15
	  height_group=8
	  nrow_group=2
	}else if(group_amount >10 && group_amount <=20){
	  nrow_group=3
	  width_group=15
	  height_group=12
	}else if(group_amount >20 && group_amount <=30){
	  nrow_group=4
	  width_group=15
	  height_group=16
	}else{
	  nrow_group=5
	  width_group=15
	  height_group=20
	}

  ##########Pre-process the data(normalize the data)##########
  cds <- preprocess_cds(cds, num_dim = num_dim, method = preprocess_method, norm_method = norm_method, residual_model_formula_str = "~sample")
  if(analysis_object=="monocle3"){
    #cds <- preprocess_cds(cds, num_dim = num_dim, method = preprocess_method, norm_method = norm_method, residual_model_formula_str = "~sample")
    pic_pc_variance_explained <- plot_pc_variance_explained(cds)
    ggsave(paste0(output_path,"/pc_variance_explained.png"), pic_pc_variance_explained)
    while(!is.null(dev.list()))dev.off()
  }
  if(analysis_object=="seurat"){
    cds@int_colData$reducedDims$PCA <- scRNAsub@reductions$pca@cell.embeddings
  }
  cat("normalize the data finished!\n")
  
  ##########Reduce dimensionality and visualize the cells##########
  if(analysis_object=="monocle3"){
    cds <- align_cds(cds, num_dim = num_dim, alignment_group = "sample") #remove batch effects
    cat("remove batch effects finished!\n")
  }

  cds <- reduce_dimension(cds, reduction_method = "UMAP", preprocess_method = preprocess_method)
  cat("reduce dimensionality finished!\n")

  if(analysis_object=="monocle3"){
    if(omics=="scRNA"){
      pic_cells <- plot_cells(cds, reduction_method = "UMAP", color_cells_by = "celltype", label_groups_by_cluster = FALSE,
                              cell_size = cell_size, group_label_size = group_label_size) + scale_color_manual(values = colour)
      ggsave(paste0(output_path,"/celltype_monocle3.png"), pic_cells, width = 7, height = 7)
      while(!is.null(dev.list()))dev.off()
      ggsave(paste0(output_path,"/celltype_monocle3.pdf"), pic_cells)
      while(!is.null(dev.list()))dev.off()
    }
    if(omics=="Spatial"){
      pic_cells <- plot_cells(cds, reduction_method = "UMAP", color_cells_by = "seurat_clusters", label_groups_by_cluster = FALSE,
                              cell_size = cell_size, group_label_size = group_label_size) + scale_color_manual(values = colour)
      ggsave(paste0(output_path,"/clusters_monocle3.png"), pic_cells, width = 7, height = 7)
      while(!is.null(dev.list()))dev.off()
      ggsave(paste0(output_path,"/clusters_monocle3.pdf"), pic_cells)
      while(!is.null(dev.list()))dev.off()
    }

    ##########Cluster your cells##########
    cds <- cluster_cells(cds, reduction_method = "UMAP", k = k_cluster_cells, cluster_method = cluster_method, resolution = resolution_cluster_cells)
    cat("cluster cells finished!\n")
    pic_partition <- plot_cells(cds, reduction_method = "UMAP", color_cells_by = "partition", label_groups_by_cluster = FALSE,
                                cell_size = cell_size, group_label_size = group_label_size) + scale_color_manual(values = colour)
    ggsave(paste0(output_path,"/partition_monocle3.png"), pic_partition, width = 7, height = 7)
    while(!is.null(dev.list()))dev.off()
    ggsave(paste0(output_path,"/partition_monocle3.pdf"), pic_partition)
    while(!is.null(dev.list()))dev.off()
  }

  if(analysis_object=="seurat"){
    ##########Replace the clustering of monocle3 with the same clustering results of Seurat##########
    cat("replace the clustering of monocle3 with the same clustering results of Seurat start...\n")
    s.umap <- scRNAsub@"reductions"$umap[[]]
    s.umap = s.umap[colnames(cds),]
    reducedDims(cds)$"UMAP" <- s.umap
    if(omics=="scRNA"){
      pic_cells <- plot_cells(cds, reduction_method = "UMAP", color_cells_by = "celltype", label_groups_by_cluster = FALSE,
                              cell_size = cell_size, group_label_size = group_label_size) + scale_color_manual(values = colour) # visualize the cells
      ggsave(paste0(output_path,"/celltype_seurat.png"), pic_cells, width = 7, height = 7)
      while(!is.null(dev.list()))dev.off()
      ggsave(paste0(output_path,"/celltype_seurat.pdf"), pic_cells)
      while(!is.null(dev.list()))dev.off()
    }
    if(omics=="Spatial"){
      pic_cells <- plot_cells(cds, reduction_method = "UMAP", color_cells_by = "seurat_clusters", label_groups_by_cluster = FALSE,
                              cell_size = cell_size, group_label_size = group_label_size) + scale_color_manual(values = colour) # visualize the cells
      ggsave(paste0(output_path,"/clusters_seurat.png"), pic_cells, width = 7, height = 7)
      while(!is.null(dev.list()))dev.off()
      ggsave(paste0(output_path,"/clusters_seurat.pdf"), pic_cells)
      while(!is.null(dev.list()))dev.off()
    }

    #####Assign the seurat cluster information#####
    s.clusters = as.character(Idents(scRNAsub))
    names(s.clusters) <- names(Idents(scRNAsub))
    s.clusters = s.clusters[colnames(cds)]
    cds@clusters$"UMAP"$"clusters" <- s.clusters
    
    #####Construct and assign the made up partition#####
    cds@clusters$UMAP$partitions <- cds@clusters$UMAP$clusters
    cds@clusters$UMAP$partitions[cds@clusters$UMAP$partitions != "1"] <- "1"
    #cds <- cluster_cells(cds, reduction_method = "UMAP", k = k_cluster_cells, cluster_method = cluster_method, resolution = resolution_cluster_cells)
    pic_partition <- plot_cells(cds, reduction_method = "UMAP", color_cells_by = "partition", label_groups_by_cluster = FALSE,
                                cell_size = cell_size, group_label_size = group_label_size) + scale_color_manual(values = colour)
    ggsave(paste0(output_path,"/partition_seurat.png"), pic_partition, width = 7, height = 7)
    while(!is.null(dev.list()))dev.off()
    ggsave(paste0(output_path,"/partition_seurat.pdf"), pic_partition)
    while(!is.null(dev.list()))dev.off()

  }

  ##########Constructing single-cell trajectories##########
  #####Learn the trajectory graph#####
  graph_control = setNames(list(3, 1, 0, FALSE, TRUE, FALSE, NULL, 10, 1e-5, 0.005, 0.01), c("euclidean_distance_ratio","geodesic_distance_ratio","minimal_branch_len","orthogonal_proj_tip","prune_graph","scale","rann.k","maxiter","eps","L1.gamma","L1.sigma"))
  cds <- learn_graph(cds, use_partition = use_partition, close_loop = FALSE, verbose = TRUE, learn_graph_control = graph_control)
  cat("learn the trajectory graph finished!\n")

  root <- unlist(strsplit(root,split=","))
  if(root[1]!="test"){
    ##########Specify the origin of the cell, orders cells according to pseudotime##########
    flag <- tryCatch({
      root_2 <- as.numeric(root)
    }, warning = function(w){
      "warning"
    })
    if(flag[1]=="warning"){
      get_earliest_principal_node  <- function(cds, time_bin=root){
        cell_ids <- which(colData(cds)[, "celltype"] == time_bin)

        closest_vertex <-cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
        closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
        root_pr_nodes <-
          igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names(which.max(table(closest_vertex[cell_ids,]))))]
      
        root_pr_nodes
      }
      cds = order_cells(cds, root_pr_nodes=get_earliest_principal_node(cds))
    }else{
      get_earliest_principal_node  <- function(cds, time_bin=root){
        cell_ids <- which(colData(cds)[, "seurat_clusters"] == time_bin)

        closest_vertex <-cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
        closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
        root_pr_nodes <-
          igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names(which.max(table(closest_vertex[cell_ids,]))))]
      
        root_pr_nodes
      }
      cds = order_cells(cds, root_pr_nodes=get_earliest_principal_node(cds))
    }
    cat("orders cells according to pseudotime finished!\n")
  }
  
  ##########Draw trajectory graph and pseudotime graph##########
  if(omics=="scRNA"){
  pic_trajectory_graph <- plot_cells(cds,
                                     color_cells_by = "celltype",
                                     reduction_method = "UMAP",
                                     label_groups_by_cluster = FALSE,
                                     label_leaves = FALSE,
                                     label_branch_points = FALSE,
                                     group_label_size = group_label_size,
                                     #graph_label_size = graph_label_size,
                                     cell_size = cell_size,
                                     trajectory_graph_segment_size = trajectory_graph_segment_size,
                                     trajectory_graph_color = "black") + scale_color_manual(values = colour)
  ggsave(paste0(output_path,"/trajectory_graph_celltype_",analysis_object,".png"), pic_trajectory_graph, width = 7, height = 7)
  while(!is.null(dev.list()))dev.off()
  ggsave(paste0(output_path,"/trajectory_graph_celltype_",analysis_object,".pdf"), pic_trajectory_graph)
  while(!is.null(dev.list()))dev.off()
  pic_trajectory_graph <- plot_cells(cds,
                                     color_cells_by = "celltype",
                                     reduction_method = "UMAP",
                                     label_groups_by_cluster = FALSE,
                                     label_leaves = TRUE,
                                     label_branch_points = TRUE,
                                     group_label_size = group_label_size,
                                     graph_label_size = graph_label_size,
                                     cell_size = cell_size,
                                     trajectory_graph_segment_size = trajectory_graph_segment_size,
                                     trajectory_graph_color = "black") + scale_color_manual(values = colour)
  ggsave(paste0(output_path,"/trajectory_graph_celltype_label_",analysis_object,".png"), pic_trajectory_graph, width = 7, height = 7)
  while(!is.null(dev.list()))dev.off()
  ggsave(paste0(output_path,"/trajectory_graph_celltype_label_",analysis_object,".pdf"), pic_trajectory_graph)
  while(!is.null(dev.list()))dev.off()
  pic_trajectory_graph_split <- plot_cells(cds,
                                           color_cells_by = "celltype",
                                           reduction_method = "UMAP",
                                           label_groups_by_cluster = FALSE,
                                           label_leaves = FALSE,
                                           label_branch_points = FALSE,
                                           group_label_size = group_label_size,
                                           #graph_label_size = graph_label_size/2,
                                           cell_size = cell_size/2,
                                           trajectory_graph_segment_size = trajectory_graph_segment_size/2,
                                           trajectory_graph_color = "black") + 
                                           facet_wrap("~celltype", nrow = nrow_celltype) + scale_color_manual(values = colour)
  ggsave(paste0(output_path,"/trajectory_graph_split_by_celltype_",analysis_object,".png"), pic_trajectory_graph_split, width = width_celltype, height = height_celltype)
  while(!is.null(dev.list()))dev.off()
  ggsave(paste0(output_path,"/trajectory_graph_split_by_celltype_",analysis_object,".pdf"), pic_trajectory_graph_split, width = width_celltype, height = height_celltype)
  while(!is.null(dev.list()))dev.off()
  }

  pic_trajectory_graph <- plot_cells(cds,
                                     color_cells_by = "seurat_clusters",
                                     reduction_method = "UMAP",
                                     label_groups_by_cluster = FALSE,
                                     label_leaves = FALSE,
                                     label_branch_points = FALSE,
                                     group_label_size = group_label_size,
                                     #graph_label_size = graph_label_size,
                                     cell_size = cell_size,
                                     trajectory_graph_segment_size = trajectory_graph_segment_size,
                                     trajectory_graph_color = "black") + scale_color_manual(values = colour)
  ggsave(paste0(output_path,"/trajectory_graph_cluster_",analysis_object,".png"), pic_trajectory_graph, width = 7, height = 7)
  while(!is.null(dev.list()))dev.off()
  ggsave(paste0(output_path,"/trajectory_graph_cluster_",analysis_object,".pdf"), pic_trajectory_graph)
  while(!is.null(dev.list()))dev.off()
  pic_trajectory_graph <- plot_cells(cds,
                                     color_cells_by = "seurat_clusters",
                                     reduction_method = "UMAP",
                                     label_groups_by_cluster = FALSE,
                                     label_leaves = TRUE,
                                     label_branch_points = TRUE,
                                     group_label_size = group_label_size,
                                     graph_label_size = graph_label_size,
                                     cell_size = cell_size,
                                     trajectory_graph_segment_size = trajectory_graph_segment_size,
                                     trajectory_graph_color = "black") + scale_color_manual(values = colour)
  ggsave(paste0(output_path,"/trajectory_graph_cluster_label_",analysis_object,".png"), pic_trajectory_graph, width = 7, height = 7)
  while(!is.null(dev.list()))dev.off()
  ggsave(paste0(output_path,"/trajectory_graph_cluster_label_",analysis_object,".pdf"), pic_trajectory_graph)
  while(!is.null(dev.list()))dev.off()
  pic_trajectory_graph_split <- plot_cells(cds,
                                           color_cells_by = "seurat_clusters",
                                           reduction_method = "UMAP",
                                           label_groups_by_cluster = FALSE,
                                           label_leaves = FALSE,
                                           label_branch_points = FALSE,
                                           group_label_size = group_label_size,
                                           #graph_label_size = graph_label_size/2,
                                           cell_size = cell_size/2,
                                           trajectory_graph_segment_size = trajectory_graph_segment_size/2,
                                           trajectory_graph_color = "black") + 
                                           facet_wrap("~seurat_clusters", nrow = nrow_cluster) + scale_color_manual(values = colour)
  ggsave(paste0(output_path,"/trajectory_graph_split_by_cluster_",analysis_object,".png"), pic_trajectory_graph_split, width = width_cluster, height = height_cluster)
  while(!is.null(dev.list()))dev.off()
  ggsave(paste0(output_path,"/trajectory_graph_split_by_cluster_",analysis_object,".pdf"), pic_trajectory_graph_split, width = width_cluster, height = height_cluster)
  while(!is.null(dev.list()))dev.off()
  pic_trajectory_graph <- plot_cells(cds,
                                     color_cells_by = "sample",
                                     reduction_method = "UMAP",
                                     label_groups_by_cluster = FALSE,
                                     label_leaves = FALSE,
                                     label_branch_points = FALSE,
                                     group_label_size = group_label_size,
                                     #graph_label_size = graph_label_size,
                                     cell_size = cell_size,
                                     trajectory_graph_segment_size = trajectory_graph_segment_size,
                                     trajectory_graph_color = "black") + scale_color_manual(values = colour)
  ggsave(paste0(output_path,"/trajectory_graph_sample_",analysis_object,".png"), pic_trajectory_graph, width = 7, height = 7)
  while(!is.null(dev.list()))dev.off()
  ggsave(paste0(output_path,"/trajectory_graph_sample_",analysis_object,".pdf"), pic_trajectory_graph)
  while(!is.null(dev.list()))dev.off()
  pic_trajectory_graph <- plot_cells(cds,
                                     color_cells_by = "sample",
                                     reduction_method = "UMAP",
                                     label_groups_by_cluster = FALSE,
                                     label_leaves = TRUE,
                                     label_branch_points = TRUE,
                                     group_label_size = group_label_size,
                                     graph_label_size = graph_label_size,
                                     cell_size = cell_size,
                                     trajectory_graph_segment_size = trajectory_graph_segment_size,
                                     trajectory_graph_color = "black") + scale_color_manual(values = colour)
  ggsave(paste0(output_path,"/trajectory_graph_sample_label_",analysis_object,".png"), pic_trajectory_graph, width = 7, height = 7)
  while(!is.null(dev.list()))dev.off()
  ggsave(paste0(output_path,"/trajectory_graph_sample_label_",analysis_object,".pdf"), pic_trajectory_graph)
  while(!is.null(dev.list()))dev.off()
  pic_trajectory_graph_split <- plot_cells(cds,
                                           color_cells_by = "sample",
                                           reduction_method = "UMAP",
                                           label_groups_by_cluster = FALSE,
                                           label_leaves = FALSE,
                                           label_branch_points = FALSE,
                                           group_label_size = group_label_size,
                                           #graph_label_size = graph_label_size/2,
                                           cell_size = cell_size/2,
                                           trajectory_graph_segment_size = trajectory_graph_segment_size/2,
                                           trajectory_graph_color = "black") + 
                                           facet_wrap("~sample", nrow = nrow_sample) + scale_color_manual(values = colour)
  ggsave(paste0(output_path,"/trajectory_graph_split_by_sample_",analysis_object,".png"), pic_trajectory_graph_split, width = width_sample, height = height_sample)
  while(!is.null(dev.list()))dev.off()
  ggsave(paste0(output_path,"/trajectory_graph_split_by_sample_",analysis_object,".pdf"), pic_trajectory_graph_split, width = width_sample, height = height_sample)
  while(!is.null(dev.list()))dev.off()
  pic_trajectory_graph <- plot_cells(cds,
                                     color_cells_by = "group",
                                     reduction_method = "UMAP",
                                     label_groups_by_cluster = FALSE,
                                     label_leaves = FALSE,
                                     label_branch_points = FALSE,
                                     group_label_size = group_label_size,
                                     #graph_label_size = graph_label_size,
                                     cell_size = cell_size,
                                     trajectory_graph_segment_size = trajectory_graph_segment_size,
                                     trajectory_graph_color = "black") + scale_color_manual(values = colour)
  ggsave(paste0(output_path,"/trajectory_graph_group_",analysis_object,".png"), pic_trajectory_graph, width = 7, height = 7)
  while(!is.null(dev.list()))dev.off()
  ggsave(paste0(output_path,"/trajectory_graph_group_",analysis_object,".pdf"), pic_trajectory_graph)
  while(!is.null(dev.list()))dev.off()
  pic_trajectory_graph <- plot_cells(cds,
                                     color_cells_by = "group",
                                     reduction_method = "UMAP",
                                     label_groups_by_cluster = FALSE,
                                     label_leaves = TRUE,
                                     label_branch_points = TRUE,
                                     group_label_size = group_label_size,
                                     graph_label_size = graph_label_size,
                                     cell_size = cell_size,
                                     trajectory_graph_segment_size = trajectory_graph_segment_size,
                                     trajectory_graph_color = "black") + scale_color_manual(values = colour)
  ggsave(paste0(output_path,"/trajectory_graph_group_label_",analysis_object,".png"), pic_trajectory_graph, width = 7, height = 7)
  while(!is.null(dev.list()))dev.off()
  ggsave(paste0(output_path,"/trajectory_graph_group_label_",analysis_object,".pdf"), pic_trajectory_graph)
  while(!is.null(dev.list()))dev.off()
  pic_trajectory_graph_split <- plot_cells(cds,
                                           color_cells_by = "group",
                                           reduction_method = "UMAP",
                                           label_groups_by_cluster = FALSE,
                                           label_leaves = FALSE,
                                           label_branch_points = FALSE,
                                           group_label_size = group_label_size,
                                           #graph_label_size = graph_label_size/2,
                                           cell_size = cell_size/2,
                                           trajectory_graph_segment_size = trajectory_graph_segment_size/2,
                                           trajectory_graph_color = "black") + 
                                           facet_wrap("~group", nrow = nrow_group) + scale_color_manual(values = colour)
  ggsave(paste0(output_path,"/trajectory_graph_split_by_group_",analysis_object,".png"), pic_trajectory_graph_split, width = width_group, height = height_group)
  while(!is.null(dev.list()))dev.off()
  ggsave(paste0(output_path,"/trajectory_graph_split_by_group_",analysis_object,".pdf"), pic_trajectory_graph_split, width = width_group, height = height_group)
  while(!is.null(dev.list()))dev.off()
  
  if(root[1]!="test"){
    pic_pseudotime <- plot_cells(cds,
                                 color_cells_by = "pseudotime",
                                 reduction_method = "UMAP",
                                 label_cell_groups = TRUE,
                                 label_leaves = FALSE,
                                 label_branch_points = FALSE,
                                 group_label_size = group_label_size,
                                 #graph_label_size = graph_label_size,
                                 cell_size = cell_size,
                                 trajectory_graph_segment_size = trajectory_graph_segment_size,
                                 trajectory_graph_color = "black")
    ggsave(paste0(output_path,"/pseudotime_",analysis_object,".png"), pic_pseudotime, width = 7, height = 7)
    while(!is.null(dev.list()))dev.off()
    ggsave(paste0(output_path,"/pseudotime_",analysis_object,".pdf"), pic_pseudotime)
    while(!is.null(dev.list()))dev.off()
    pic_pseudotime <- plot_cells(cds,
                                 color_cells_by = "pseudotime",
                                 reduction_method = "UMAP",
                                 label_cell_groups = TRUE,
                                 label_leaves = TRUE,
                                 label_branch_points = TRUE,
                                 group_label_size = group_label_size,
                                 graph_label_size = graph_label_size,
                                 cell_size = cell_size,
                                 trajectory_graph_segment_size = trajectory_graph_segment_size,
                                 trajectory_graph_color = "black")
    ggsave(paste0(output_path,"/pseudotime_label_",analysis_object,".png"), pic_pseudotime, width = 7, height = 7)
    while(!is.null(dev.list()))dev.off()
    ggsave(paste0(output_path,"/pseudotime_label_",analysis_object,".pdf"), pic_pseudotime)
    while(!is.null(dev.list()))dev.off()
    if(omics=="scRNA"){
    pic_pseudotime_split <- plot_cells(cds,
                                       color_cells_by = "pseudotime",
                                       reduction_method = "UMAP",
                                       label_cell_groups = FALSE,
                                       label_leaves = FALSE,
                                       label_branch_points = FALSE,
                                       group_label_size = group_label_size,
                                       #graph_label_size = graph_label_size,
                                       cell_size = cell_size,
                                       trajectory_graph_segment_size = trajectory_graph_segment_size,
                                       trajectory_graph_color = "black") +
                                       facet_wrap("~celltype", nrow = nrow_celltype)
    ggsave(paste0(output_path,"/pseudotime_split_by_celltype_",analysis_object,".png"), pic_pseudotime_split, width = width_celltype, height = height_celltype)
    while(!is.null(dev.list()))dev.off()
    ggsave(paste0(output_path,"/pseudotime_split_by_celltype_",analysis_object,".pdf"), pic_pseudotime_split, width = width_celltype, height = height_celltype)
    while(!is.null(dev.list()))dev.off()
    }
    pic_pseudotime_split <- plot_cells(cds,
                                       color_cells_by = "pseudotime",
                                       reduction_method = "UMAP",
                                       label_cell_groups = FALSE,
                                       label_leaves = FALSE,
                                       label_branch_points = FALSE,
                                       group_label_size = group_label_size,
                                       #graph_label_size = graph_label_size,
                                       cell_size = cell_size/2,
                                       trajectory_graph_segment_size = trajectory_graph_segment_size/2,
                                       trajectory_graph_color = "black") +
                                 facet_wrap("~seurat_clusters", nrow = nrow_cluster)
    ggsave(paste0(output_path,"/pseudotime_split_by_cluster_",analysis_object,".png"), pic_pseudotime_split, width = width_cluster, height = height_cluster)
    while(!is.null(dev.list()))dev.off()
    ggsave(paste0(output_path,"/pseudotime_split_by_cluster_",analysis_object,".pdf"), pic_pseudotime_split, width = width_cluster, height = height_cluster)
    while(!is.null(dev.list()))dev.off()
    if(omics=="scRNA"){
    pic_pseudotime_split <- plot_cells(cds,
                                       color_cells_by = "pseudotime",
                                       reduction_method = "UMAP",
                                       label_cell_groups = FALSE,
                                       label_leaves = FALSE,
                                       label_branch_points = FALSE,
                                       group_label_size = group_label_size,
                                       #graph_label_size = graph_label_size,
                                       cell_size = cell_size/2,
                                       trajectory_graph_segment_size = trajectory_graph_segment_size/2,
                                       trajectory_graph_color = "black") +
                                 facet_wrap("~group", nrow = nrow_group)
    ggsave(paste0(output_path,"/pseudotime_split_by_group_",analysis_object,".png"), pic_pseudotime_split, width = width_group, height = height_group)
    while(!is.null(dev.list()))dev.off()
    ggsave(paste0(output_path,"/pseudotime_split_by_group_",analysis_object,".pdf"), pic_pseudotime_split, width = width_group, height = height_group)
    while(!is.null(dev.list()))dev.off()
    }
    pic_pseudotime_split <- plot_cells(cds,
                                       color_cells_by = "pseudotime",
                                       reduction_method = "UMAP",
                                       label_cell_groups = FALSE,
                                       label_leaves = FALSE,
                                       label_branch_points = FALSE,
                                       group_label_size = group_label_size,
                                       #graph_label_size = graph_label_size,
                                       cell_size = cell_size/2,
                                       trajectory_graph_segment_size = trajectory_graph_segment_size/2,
                                       trajectory_graph_color = "black") +
                                 facet_wrap("~sample", nrow = nrow_sample)
    ggsave(paste0(output_path,"/pseudotime_split_by_sample_",analysis_object,".png"), pic_pseudotime_split, width = width_sample, height = height_sample)
    while(!is.null(dev.list()))dev.off()
    ggsave(paste0(output_path,"/pseudotime_split_by_sample_",analysis_object,".pdf"), pic_pseudotime_split, width = width_sample, height = height_sample)
    while(!is.null(dev.list()))dev.off()
  }
  
  ##########Working with 3D trajectories##########
  cds_3d <- reduce_dimension(cds, max_components = 3, reduction_method = "UMAP", preprocess_method = preprocess_method)
  if(analysis_object=="seurat"){
    scRNAsub.3d <- RunUMAP(scRNAsub,
                           dims = 1:num_dim,
                           n.components = 3L)
  
    cds.embed.3d <- cds_3d@int_colData$reducedDims$UMAP
    int.embed.3d <- Embeddings(scRNAsub.3d, reduction = "umap")
    int.embed.3d <- int.embed.3d[rownames(cds.embed.3d),]
    cds_3d@int_colData$reducedDims$UMAP <- int.embed.3d
  }
  cds_3d <- cluster_cells(cds_3d, reduction_method = "UMAP", k = k_cluster_cells, cluster_method = cluster_method, resolution = resolution_cluster_cells)
  
  #graph_control = setNames(list(3, 1, 0, FALSE, TRUE, FALSE, NULL, 10, 1e-5, 0.005, 0.01), c("euclidean_distance_ratio","geodesic_distance_ratio","minimal_branch_len","orthogonal_proj_tip","prune_graph","scale","rann.k","maxiter","eps","L1.gamma","L1.sigma"))
  cds_3d <- learn_graph(cds_3d, use_partition = use_partition, close_loop = FALSE, verbose = TRUE, learn_graph_control = graph_control)
  if(root[1]!="test"){
    cds_3d <- order_cells(cds_3d, root_pr_nodes=get_earliest_principal_node(cds))
  }
  
  if(omics=="scRNA"){
  pic_cells_3D <- plot_cells_3d(cds_3d,
                                color_cells_by = "celltype",
                                cell_size = 6.5,
                                reduction_method = c("UMAP"), color_palette = colour)
  htmlwidgets::saveWidget(as_widget(pic_cells_3D), paste0(output_path,"/cells_3D_",analysis_object,".html"))

  #pic_partition_3D <- plot_cells_3d(cds_3d,
  #                                  color_cells_by = "partition",
  #                                  cell_size = 6.5,
  #                                  reduction_method = c("UMAP"),
  #                                  trajectory_graph_segment_size = 2,
  #                                  trajectory_graph_color = "black", color_palette = colour)
  #htmlwidgets::saveWidget(as_widget(pic_partition_3D), paste0(output_path,"/partition_3D_",analysis_object,".html"))
    
  #pic_trajectory_graph_3D <- plot_cells_3d(cds_3d,
  #                                         color_cells_by = "celltype",
  #                                         cell_size = 6.5,
  #                                         reduction_method = c("UMAP"),
  #                                         trajectory_graph_segment_size = 2,
  #                                         trajectory_graph_color = "black", color_palette = colour)
  #htmlwidgets::saveWidget(as_widget(pic_trajectory_graph_3D), paste0(output_path,"/trajectory_graph_3D_",analysis_object,".html"))
  }

  if(root[1]!="test"){      
    pic_pseudotime_3D <- plot_cells_3d(cds_3d,
                                       color_cells_by = "pseudotime",
                                       cell_size = 6.5,
                                       reduction_method = c("UMAP"),
                                       trajectory_graph_segment_size = 2,
                                       trajectory_graph_color = "black", color_palette = colour)
    htmlwidgets::saveWidget(as_widget(pic_pseudotime_3D), paste0(output_path,"/pseudotime_3D_",analysis_object,".html"))
  }
  cat("working with 3D trajectories finished!\n")

  ##########Finding genes that change as a function of pseudotime##########
  source("/PERSONALBIO/work/singlecell/s04/software/Scripts/Monocle3/graph_test.R")
  Track_genes <- graph_test(cds, neighbor_graph = "principal_graph", cores = 6)
  write.csv(Track_genes, paste0(output_path,"/Trajectory_genes_all_",analysis_object,".csv"), row.names = F)
  
  ##########Plot top10 trajectory genes##########
  Track_genes_select <-subset(Track_genes, q_value < 0.05)
  Track_genes_select <- data.frame(Track_genes_select)
  Track_genes_sig <- Track_genes_select %>%top_n(n=10, morans_I) %>% pull(gene_short_name) %>% as.character()
  if(omics=="Spatial"){
  pic_top10_Trajectory_genes <- plot_genes_in_pseudotime(cds[Track_genes_sig,], color_cells_by = "celltype", min_expr = 0.5, ncol = 2) + scale_color_manual(values = colour)
  ggsave(paste0(output_path,"/Top10_Trajectory_genes_celltype_",analysis_object,".png"), pic_top10_Trajectory_genes)
  while(!is.null(dev.list()))dev.off()
  ggsave(paste0(output_path,"/Top10_Trajectory_genes_celltype_",analysis_object,".pdf"), pic_top10_Trajectory_genes)
  while(!is.null(dev.list()))dev.off()
  }
  pic_top10_Trajectory_genes <- plot_genes_in_pseudotime(cds[Track_genes_sig,], color_cells_by = "seurat_clusters", min_expr = 0.5, ncol = 2) + scale_color_manual(values = colour)
  ggsave(paste0(output_path,"/Top10_Trajectory_genes_cluster_",analysis_object,".png"), pic_top10_Trajectory_genes)
  while(!is.null(dev.list()))dev.off()
  ggsave(paste0(output_path,"/Top10_Trajectory_genes_cluster_",analysis_object,".pdf"), pic_top10_Trajectory_genes)
  while(!is.null(dev.list()))dev.off()
  
  pic_top10_Trajectory_genes_featureplot <- plot_cells(cds,genes = Track_genes_sig, show_trajectory_graph = FALSE,
                                                       label_cell_groups = FALSE, label_leaves = FALSE)
  pic_top10_Trajectory_genes_featureplot$facet$params$ncol <- 5
  ggsave(paste0(output_path,"/Top10_Trajectory_genes_featureplot_",analysis_object,".png"),pic_top10_Trajectory_genes_featureplot, width = 20, height = 10)
  while(!is.null(dev.list()))dev.off()
  ggsave(paste0(output_path,"/Top10_Trajectory_genes_featureplot_",analysis_object,".pdf"),pic_top10_Trajectory_genes_featureplot, width = 20, height = 10)
  while(!is.null(dev.list()))dev.off()

  ##########Draw top50 trajectory genes heatmap##########
  genes <- Track_genes_select %>%top_n(n=50, morans_I) %>% pull(gene_short_name) %>% as.character()
  #sig_gene <- subset(Track_genes, q_value < 0.05)
  #genes <- row.names(subset(sig_gene, morans_I >= quantile(sig_gene$morans_I)[4]))
  if(omics=="scRNA"){
    heatmap_matrix <- GetAssayData(scRNAsub,slot = 'data', assay = 'RNA')[match(genes,rownames(scRNAsub)),order(pseudotime(cds))]
  }
  if(omics=="Spatial"){
    heatmap_matrix <- GetAssayData(combin.data,slot = 'data', assay = 'Spatial')[match(genes,rownames(combin.data)),order(pseudotime(cds))]
  }
  heatmap_matrix.raw <- heatmap_matrix
  heatmap_matrix <- t(apply(heatmap_matrix,1,function(x){smooth.spline(x,df=3)$y}))
  heatmap_matrix <- heatmap_matrix[!apply(heatmap_matrix, 1, sd) == 0, ]
  heatmap_matrix <- Matrix::t(scale(Matrix::t(heatmap_matrix), center = TRUE))
  heatmap_matrix <- heatmap_matrix[is.na(row.names(heatmap_matrix)) == FALSE, ]
  # heatmap_matrix[is.nan(heatmap_matrix)] <- 0
  heatmap_matrix[heatmap_matrix > 3] <- 3
  heatmap_matrix[heatmap_matrix < -3] <- -3
  row_dist <- as.dist((1 - cor(Matrix::t(heatmap_matrix)))/2)
  if(omics=="scRNA"){
    label=HeatmapAnnotation(celltype = scRNAsub@meta.data$celltype)
  }
  if(omics=="Spatial"){
    label=HeatmapAnnotation(clusters = combin.data@meta.data$seurat_clusters)
  }
  pic_heatmap <- Heatmap(heatmap_matrix,
                         name = "z-score",
                         col = colorpanel(100 , low = "blue", mid = "white", high="red"),
                         show_row_names = TRUE,
                         show_column_names = FALSE,
                         #row_names_gp = gpar(fontsize = 6),
                         clustering_distance_rows = row_dist,
                         clustering_method_rows = "ward.D2",
                         clustering_method_columns = "ward.D2",
                         row_title_rot = 0,
                         cluster_rows = TRUE,
                         cluster_row_slices = FALSE,
                         cluster_columns = FALSE,
                         right_annotation = NULL,
                         top_annotation = label,
                         use_raster = F)
  #png(paste0(output_path,"/Top50_trajectory_genes_heatmap_",analysis_object,".png"))
  #print(pic_heatmap)
  #while(!is.null(dev.list()))dev.off()
  pdf(paste0(output_path,"/Top50_trajectory_genes_heatmap_",analysis_object,".pdf"))
  print(pic_heatmap)
  while(!is.null(dev.list()))dev.off()
  cat("finding genes that change as a function of pseudotime finished!\n")

  #####collect the trajectory-variable genes into modules#####
  Track_genes_select_2 <- Track_genes_select %>% pull(gene_short_name) %>% as.character()
  gene_module_df <- find_gene_modules(cds[Track_genes_select_2,], k = k_find_gene_modules, resolution = c(resolution_find_gene_modules))
  write.csv(gene_module_df, paste0(output_path,"/Genes_Module_",analysis_object,".csv"), row.names = F)
  #####Plot the aggregate module scores within each group of cell types as annotated#####
  if(omics=="scRNA"){
    cell_group_df <- tibble::tibble(cell = row.names(colData(cds)), 
                                    cell_group = colData(cds)$celltype)
  }
  if(omics=="Spatial"){
    cell_group_df <- tibble::tibble(cell = row.names(colData(cds)), 
                                    cell_group = colData(cds)$seurat_clusters)
  }
  agg_mat <- aggregate_gene_expression(cds, gene_module_df, cell_group_df)
  row.names(agg_mat) <- stringr::str_c("Module", row.names(agg_mat))
  pic_gene_module <- pheatmap(agg_mat,
                              scale="column", clustering_method = "ward.D2")
  gene_module_df <- data.frame(gene_module_df)                            
  height_module <- length(table(gene_module_df$module))*0.185
  if(omics=="scRNA"){
    width_module <- length(table(scRNAsub@meta.data$celltype))*0.85
  }
  if(omics=="Spatial"){
    width_module <- length(table(combin.data@meta.data$seurat_clusters))*0.85
  }
  png(paste0(output_path,"/Genes_Module_",analysis_object,".png"), width = width_module*100, height = height_module*100)
  print(pic_gene_module)
  while(!is.null(dev.list()))dev.off()
  pdf(paste0(output_path,"/Genes_Module_",analysis_object,".pdf"), width = width_module, height = height_module)
  print(pic_gene_module)
  while(!is.null(dev.list()))dev.off()
  cat("collect the trajectory-variable genes into modules finished!\n")

  if(omics=="Spatial"){
    pseudotime <- pseudotime(cds,reduction_method = 'UMAP')
    pseudotime <- pseudotime[rownames(scRNAsub@meta.data)]
    scRNAsub$pseudotime <- pseudotime
    pseudotime[which(pseudotime==Inf)] <- 0
    SpatialFeaturePlot <- SpatialFeaturePlot(scRNAsub, features = c("pseudotime"), images='image')
    ggsave(paste0(output_path,"/SpatialFeaturePlot_pseudotime.png"), SpatialFeaturePlot)
    while(!is.null(dev.list()))dev.off()
    ggsave(paste0(output_path,"/SpatialFeaturePlot_pseudotime.pdf"), SpatialFeaturePlot)
    while(!is.null(dev.list()))dev.off()
  }
  
  ##########SaveRDS##########
  saveRDS(cds, file =paste0(output_path,"/cds_object.rds"))
  ##source("/PERSONALBIO/work/singlecell/s04/software/Scripts/Monocle3/R-monocle3-1.3.1/io.R")
  ##cds_path <- paste0(output_path,"/cds_object")
  ##dir.create(cds_path, recursive = T)
  ##save_monocle_objects(cds = cds, directory_path = cds_path, comment='This is cds.')
  #pseudotime <- pseudotime(cds,reduction_method = 'UMAP')
  #pseudotime <- pseudotime[rownames(scRNAsub@meta.data)]
  #scRNAsub$pseudotime <- pseudotime
  ##pseudotime[which(pseudotime==Inf)] <- 0
  ##p <- FeaturePlot(scRNAsub, reduction ="umap", features = "pseudotime")
  ##ggsave(paste0(output_path,"/Pseudotime_Seurat.png"), p)
  ##while(!is.null(dev.list()))dev.off()
  #saveRDS(scRNAsub, file =paste0(output_path,"/Pseudotime.rds"))

  system(paste0("cp /PERSONALBIO/work/singlecell/s04/software/Scripts/Monocle3/Monocle3结果说明.pdf ",output_path,"/"))
}

run_monocle3(seurat_obj = opt$rds, select_clusters = opt$select_clusters,
             output_path = opt$output,
             preprocess_method = opt$preprocess_method, norm_method = opt$norm_method,
             num_dim = opt$num_dim,
             k_cluster_cells = opt$k_nearest_neighbor_cluster_cells,
             cluster_method = opt$cluster_method,
             resolution_cluster_cells = opt$resolution_cluster_cells,
             use_partition = opt$use_partition,
             root = opt$root,
             k_find_gene_modules = opt$k_nearest_neighbor_find_gene_modules,
             resolution_find_gene_modules = opt$resolution_find_gene_modules,
             analysis_object = opt$analysis_object,
             cell_size = opt$cell_size,
             group_label_size = opt$group_label_size,
             graph_label_size = opt$graph_label_size,
             trajectory_graph_segment_size = opt$trajectory_graph_segment_size,
             omics = opt$omics )