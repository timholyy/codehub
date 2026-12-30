#' @TODO 基于cellphonedb识别细胞互作
#' @param seurat_obj 聚类后的seurat对象
#' @param outdir 输出目录，注意把最后的"/"写全，例如"/your_path/res/cell_communication_res/"
#' @param cluster_col 以哪一列作为细胞分群标签
#' @returnType character
#' @return 运行命令
#
#' @author ZGX
# 
cellchat_network_plot <- function(cellchat_obj=NULL, outdir=NULL, pathways.show=NULL){
  library(CellChat)
  # Compute the network centrality scores
  # cellchat_obj <- netAnalysis_computeCentrality(cellchat_obj, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways
  # 细胞亚群水平，输出细胞间通讯网络
  print("Running for netVisual_circle ...")
  groupSize <- as.numeric(table(cellchat_obj@idents))
  outfile_tmp <- paste0(outdir, "0.netVisual_circle.pdf")
  pdf(outfile_tmp)
  netVisual_circle(cellchat_obj@net$count, vertex.weight = groupSize, weight.scale = TRUE, label.edge= FALSE, title.name = "Number of interactions")
  netVisual_circle(cellchat_obj@net$weight, vertex.weight = groupSize, weight.scale = TRUE, label.edge= FALSE, title.name = "Interaction weights/strength")
  dev.off()
  # 判断incoming-outgoing的决定性细胞亚群
  outfile_tmp <- paste0(outdir, "1.signaling_dominant_scatter.pdf")
  ggobj_tmp <- netAnalysis_signalingRole_scatter(cellchat_obj) +
    geom_abline(intercept = 0, slope = 1, colour = "lightgrey", linetype = "dashed", linewidth = 1)
  pdf(outfile_tmp)
  print(ggobj_tmp)
  dev.off()
  outfile_tmp <- paste0(outdir, "1.signaling_dominant_heatmap.pdf")
  pdf(outfile_tmp)
  print(netAnalysis_signalingRole_heatmap(cellchat_obj, pattern = "outgoing"))
  print(netAnalysis_signalingRole_heatmap(cellchat_obj, pattern = "incoming"))
  dev.off()

  # 针对特定通路或全部通路，输出该通路在细胞亚群间的作用及对应LR pairs的贡献
  if(is.null(pathways.show)){
    pathways.show.all <- cellchat_obj@netP$pathways
  }else{
    pathways.show.all <- pathways.show
  }
  # Access all the signaling pathways showing significant communications
  for(pathways.show in pathways.show.all){
    outfile_tmp <- paste0(outdir, "2.netVisual_", pathways.show, ".pdf")
    pdf(outfile_tmp)
    netVisual_aggregate(cellchat_obj, signaling = pathways.show, layout = "circle")
    netVisual_heatmap(cellchat_obj, signaling = pathways.show, color.heatmap = "Reds")
    netAnalysis_contribution(cellchat_obj, signaling = pathways.show)
    dev.off()
    # # Compute the network centrality scores
    # cellchat_obj <- netAnalysis_computeCentrality(cellchat_obj, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways
    # Visualize the computed centrality scores using heatmap, allowing ready identification of major signaling roles of cell groups
    outfile_tmp <- paste0(outdir, "2.centrality_scores_", pathways.show, ".pdf")
    pdf(outfile_tmp)
    netAnalysis_signalingRole_network(cellchat_obj, signaling = pathways.show)
    dev.off()
  }
  return(cellchat_obj)
}