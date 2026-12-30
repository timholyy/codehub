#' @TODO 基于cellphonedb识别细胞互作
#' @param seurat_obj 聚类后的seurat对象
#' @param outdir 输出目录，注意把最后的"/"写全，例如"/your_path/res/cell_communication_res/"
#' @param cluster_col 以哪一列作为细胞分群标签
#' @returnType character
#' @return 运行命令
#
#' @author ZGX
# 
# cluster_col <- "RNA_snn_res.0.3"
# seurat_clust_obj <- clust_KC_anno_list[["seurat_obj_clust"]]
# use.db <- "Secreted Signaling"
# population.size=FALSE
# # \item{population.size}{whether consider the proportion of cells in each group across all sequenced cells.
# # Set population.size = FALSE if analyzing sorting-enriched single cells, to remove the potential artifact of population size.
# # Set population.size = TRUE if analyzing unsorted single-cell transcriptomes, with the reason that abundant cell populations tend to send collectively stronger signals than the rare cell populations.}
# raw.use = TRUE
# \item{raw.use}{whether use the raw data (i.e., `object@data.signaling`) or the projected data (i.e., `object@data.project`).
# Set raw.use = FALSE to use the projected data when analyzing single-cell data with shallow sequencing depth because the projected data could help to reduce the dropout effects of signaling genes, in particular for possible zero expression of subunits of ligands/receptors.}


# >  unique(CellChatDB$interaction$annotation)
# [1] "Secreted Signaling" "ECM-Receptor"       "Cell-Cell Contact"
cci_cellchat_core <- function(seurat_clust_obj=NULL, cluster_col=NULL, use.db=NULL, population.size=FALSE, raw.use = TRUE, min.cells = 10){
  library(CellChat)
  # devtools::install_version("dplyr", version = "1.0.6", repos = "http://cran.us.r-project.org")
  # 提取数据
  data_matrix <- seurat_clust_obj@assays$RNA@data
  identity_matrix <- NA
  # 判断cluster name是否以数字开头
  if(length(grep("^[0-9]", as.character(unique(seurat_clust_obj@meta.data[, cluster_col]))))>0){
    identity_matrix <- data.frame(labels=paste0("clust_", seurat_clust_obj@meta.data[, cluster_col]), row.names=rownames(seurat_clust_obj@meta.data))
  }else{
    identity_matrix <- data.frame(labels=as.character(seurat_clust_obj@meta.data[, cluster_col]), row.names=rownames(seurat_clust_obj@meta.data))
  }
  # 设置cellchat对象
  print("Creating CellChat object ...")
  cellchat_obj <- createCellChat(object =data_matrix, meta = identity_matrix, group.by = "labels")
  cellchat_obj <- setIdent(cellchat_obj, ident.use = "labels")
  # 导入配受体数据库
  if(is.null(use.db)){
    cellchat_obj@DB <- CellChatDB.human
  }else{
    CellChatDB.use <- subsetDB(CellChatDB.human, search = use.db)
    cellchat_obj@DB <- CellChatDB.use
  }
  # subset the expression data of signaling genes for saving computation cost
  cellchat_obj <- subsetData(cellchat_obj) 
  # 设置并行计算，设置每个worker的最大内存
  max_memory=4000
  options(future.globals.maxSize= max_memory*1024^2)
  future::plan("multiprocess", workers = 4)
  # 计算过表达的signaling genes and LR pairs
  print("Calculating for over-expressed signaling genes associated with each cell group ...")
  cellchat_obj <- identifyOverExpressedGenes(cellchat_obj)
  print("Calculating for over-expressed ligand-receptor interactions (pairs) within the used CellChatDB ...")
  cellchat_obj <- identifyOverExpressedInteractions(cellchat_obj)
  # 推断细胞间相互作用
  if(raw.use){
    # population.size=FALSE
    # raw.use = TRUE
    cellchat_obj <- computeCommunProb(object=cellchat_obj, type = "triMean", population.size=population.size, raw.use = raw.use, do.fast = TRUE)
    # type = c("triMean", "truncatedMean", "median"),
  }else{
    print("Warning! Using projection data to reduces the dropout effects for analyzing single-cell data with shallow sequencing depth ...")
    print("Projecting gene expression data onto PPI network ...")
    cellchat_obj <- projectData(cellchat_obj, PPI.human)
    # This function is useful when analyzing single-cell data with shallow sequencing depth 
    # because the projection reduces the dropout effects of signaling genes, in particular for possible zero expression of subunits of ligands/receptors
    cellchat_obj <- computeCommunProb(object=cellchat_obj, type = "triMean", population.size=population.size, raw.use = raw.use, do.fast = TRUE)
  }
  # computeCommunProb将返回CellChat对象，该对象将包含slot 'net'
  # object@net$prob is the inferred communication probability (strength) array, where the first, second and third dimensions represent a source, target and ligand-receptor pair, respectively.
  # USER can access all the inferred cell-cell communications using the function 'subsetCommunication(object)', which returns a data frame.
  # object@net$pval is the corresponding p-values of each interaction
  # 过滤只有少数细胞的互作结果
  cellchat_obj <- filterCommunication(cellchat_obj, min.cells = min.cells)
  # Compute the communication probability on signaling pathway level by summarizing all related ligands/receptors
  cellchat_obj <- computeCommunProbPathway(cellchat_obj, thresh=0.05)
  cellchat_obj <- aggregateNet(cellchat_obj)
  # Compute the network centrality scores
  cellchat_obj <- netAnalysis_computeCentrality(cellchat_obj, slot.name = "netP")
  # 退出并行
  future::plan("sequential")
  return(cellchat_obj)
}

