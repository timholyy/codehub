#' @TODO 基于velocyto输出轨迹推断图
#' @param ldat 读入的loom对象
#' @param seurat_obj_clust 具有注释信息的seurat对象
#' @param sample_id 样本名
#' @param anno_col 哪一列作为细胞亚群的标记
#' @param cluster_colors 细胞亚群配色向量
# > cluster_colors
#          KC_diff.KCNK7         KC_diff.ATP5MF KC_proliferating.PTTG1 
#              "#DC050C"              "#FB8072"              "#1965B0" 
#          KC_Mix.TM4SF1           KC_diff.CD24      KC_undiff.COL17A1 
#              "#7BAFDE"              "#882E72"              "#B17BA6" 
#  KC_proliferating.TYMS KC_proliferating.CCND1       KC_undiff.IGFBP3 
#              "#FF7F00"              "#FDB462"              "#E7298A" 
#        KC_diff.ATP5MC2         KC_diff.HILPDA        KC_diff.GADD45B 
#              "#E78AC3"              "#33A02C"              "#B2DF8A" 
#' @param correct_cellname 校正细胞名字，seurat的细胞名和loom返回的不一致，例如
  # 可以看到loom多了样本名作为前缀，以及x作为后缀
  # > head(colnames(emat))
  # [1] "non_rep1:AAACCTGAGTGGAGAAx" "non_rep1:AAAGCAATCATGCTCCx"
  # [3] "non_rep1:AACACGTGTCCGAAGAx" "non_rep1:AAACGGGAGGTGGGTTx"
  # [5] "non_rep1:AAACGGGTCCTAAGTGx" "non_rep1:AAATGCCAGGAGCGAGx"
  # 而seurat对象，多了数字编码的后缀
  # > head(colnames(seurat_obj_clust))
  # [1] "AAACCTGAGCACACAG-1_4" "AAACCTGCAAGCCCAC-1_4" "AAACCTGCAATCTGCA-1_4"
  # [4] "AAACCTGCACCTCGTT-1_4" "AAACCTGCACGTAAGG-1_4" "AAACCTGCAGGAATCG-1_4"
#' @param fit.quantile 
#' @param num_cores 并行计算调用的核心数
# 注意使用n.cores进行并行计算的时候有可能会出现如下错误：
# Warning message:
# In parallel::mclapply(sn(rownames(conv.emat.norm)), function(gn) { :
#   scheduled cores 10, 30, 46 did not deliver results, all values of the jobs will be affected
# 这种错误的出现有可能是因为child process dies/crashes
# 建议重新运行
#
#' @returnType 
#' @return 
#
#' @author ZGX
#
trajectory_velocity <- function(ldat=NULL, seurat_obj_clust=NULL, outfile=NULL, sample_id=NULL, anno_col=NULL, cluster_colors=NULL, correct_cellname=TRUE, fit.quantile = 0.02, num_cores=48){
  library(velocyto.R)
  print("creating data object ...")
  # 提取数据
  emat <- ldat$spliced
  nmat <- ldat$unspliced
  # 注意，velocyto返回的细胞名与seurat对象中的不一致，需要重新校正
  if(correct_cellname){
    seurat_suffix <- unique(gsub(".*-", "-", colnames(seurat_obj_clust)))
    colnames(nmat) <- gsub(paste0(sample_id, "\\:"), "", gsub("x$", seurat_suffix, colnames(nmat)))
    colnames(emat) <- gsub(paste0(sample_id, "\\:"), "", gsub("x$", seurat_suffix, colnames(emat)))
  }
  # 提取共有的细胞
  com_cells <- intersect(colnames(emat), colnames(seurat_obj_clust))
  print(paste("Totally,", length(com_cells), "common cells were remained ..."))
  print(paste("seurat cells:", length(colnames(seurat_obj_clust))))
  print(paste("loom cells:", length(colnames(emat))))
  emat <- emat[, com_cells]
  nmat <- nmat[, com_cells]
  seurat_obj_clust_sub <- subset(seurat_obj_clust, cells = com_cells)
  # 获取细胞亚群注释
  cluster_label <- seurat_obj_clust_sub@meta.data
  cluster.label <- cluster_label[, anno_col]
  names(cluster.label) <- rownames(cluster_label)
  # 基于表达水平，过滤基因
  print("filtering genes by cluster expression ...")
  emat <- filter.genes.by.cluster.expression(emat, cluster.label, min.max.cluster.average = 0.5)
  nmat <- filter.genes.by.cluster.expression(nmat, cluster.label, min.max.cluster.average = 0.05)
  # 提取降维后的坐标 -- UMAP
  data_emb <- seurat_obj_clust_sub@reductions$umap@cell.embeddings
  # 计算细胞间距离
  seurat_obj_clust_sub.dist <- as.dist(1-armaCor(t(seurat_obj_clust_sub@reductions$umap@cell.embeddings)))
  # 设定细胞亚群颜色
  cell.colors <- cluster_colors[cluster.label]
  names(cell.colors) <- names(cluster.label)
  # 计算RNA velocity
  print("estimating gene relative velocity ...")
  rvel.cd <- gene.relative.velocity.estimates(emat, nmat, deltaT=1, kCells=25, cell.dist=seurat_obj_clust_sub.dist, fit.quantile=fit.quantile, n.cores=num_cores)
  # 可视化
  print("printing gene relative velocity ...")
  pdf(outfile)
  data_visual <- show.velocity.on.embedding.cor(emb=data_emb, vel=rvel.cd, n = 100, scale = "log", cell.colors = ac(x = cell.colors, alpha = 0.5), 
    cex = 0.8, arrow.scale = 3, show.grid.flow = TRUE, min.grid.cell.mass = 0.5, grid.n = 40, arrow.lwd = 1, 
    do.par = FALSE, cell.border.alpha = 0.1, n.cores=num_cores, return.details=TRUE)
  dev.off()
  # Value:
  # if return.details=F, returns invisible list containing transition
  # probability matrix ($tp) and the velocity-(expression delta) 
  # correlation matrix ($cc). If return.details=T, returns a more
  # extended list that can be passed as veloinfo to
  # pagoda2::p2.make.pagoda1.app() for visualization
  #
  # > names(data_visual)
  # [1] "tp"       "cc"       "garrows"  "arrows"   "vel"      "eshifts"  "gvel"    
  # [8] "geshifts" "scale"   
  #
  # 返回结果
  res_list <- list(emat=emat, nmat=nmat, emb=data_emb, cell.colors=cell.colors, cell.dist=seurat_obj_clust_sub.dist, rvel.cd=rvel.cd, data_visual=data_visual)
  return(res_list)
}
