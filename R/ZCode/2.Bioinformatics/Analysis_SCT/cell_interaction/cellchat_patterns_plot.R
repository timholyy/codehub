#' @TODO 基于cellphonedb识别细胞互作
#' @param seurat_obj 聚类后的seurat对象
#' @param outdir 输出目录，注意把最后的"/"写全，例如"/your_path/res/cell_communication_res/"
#' @param cluster_col 以哪一列作为细胞分群标签
#' @returnType character
#' @return 运行命令
#
#' @author ZGX
# 
cellchat_patterns_plot <- function(cellchat_obj=NULL, outdir=NULL, pattern_type="outgoing", opt_method="Silhouette"){
  library(CellChat)
  library(NMF)
  library(ggalluvial)
  # 确定最优的K值
  print("Comfirming optK ...")
  outfile_tmp <- paste0(outdir, "selectK.", pattern_type, ".pdf")
  optk_res <- selectK(cellchat_obj, pattern = pattern_type)
  ggsave(filename=outfile_tmp, plot=optk_res)
  score_silhouette <- subset(optk_res$data, Measure=="Silhouette")
  score_cophenetic <- subset(optk_res$data, Measure=="Cophenetic")
  optk_silhouette <- score_silhouette[which.max(score_silhouette[,"score"]), "k"]
  delta_cophenetic <- score_cophenetic[, "score"]-c(score_cophenetic[-1, "score"], score_cophenetic[dim(score_cophenetic)[2], "score"])
  optk_cophenetic <- score_cophenetic[which.max(delta_cophenetic)-1, "k"]
  optk <- c(optk_cophenetic, optk_silhouette)
  names(optk) <- c("Cophenetic", "Silhouette")
  print(optk)
  print(paste("And we used optk =", optk[opt_method]))
  print("Identifying communication patterns ...")
  cellchat_obj <- identifyCommunicationPatterns(cellchat_obj, pattern = pattern_type, k = optk[opt_method])
  print("Plotting ...")
  outfile_tmp <- paste0(outdir, "communication_patterns_river.", pattern_type, ".pdf")
  # pdf(outfile_tmp)
  # Visualize the communication pattern using river plot
  gg1 <- netAnalysis_river(cellchat_obj, pattern = pattern_type)
  ggsave(filename=outfile_tmp, plot=gg1)
  # Visualize the communication pattern using dot plot
  outfile_tmp <- paste0(outdir, "communication_patterns_dot.", pattern_type, ".pdf")
  gg2 <- netAnalysis_dot(cellchat_obj, pattern = pattern_type)
  ggsave(filename=outfile_tmp, plot=gg2)
  # netAnalysis_river(cellchat, pattern = "incoming")
  # dev.off()
  return(cellchat_obj)
}