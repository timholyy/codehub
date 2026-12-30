#' @TODO 基于AUC方法识别每个细胞亚群的marker name
# 计算基因区分特定亚群和其他亚群的能力(AUC)，提取AUC最大的基因作为该细胞亚群的名字
#' @param seurat_obj_scaled 标准化后的seurat对象，用于获得基因表达值，并基于该表达值进行AUC计算
# 这个根据情况可能要重新算，因为默认提取的2000 vst基因中，可能并不完全包含亚群中显著上调的基因
#' @param metadata 来源于聚类后的seurat对象，包含cluster label列，行为细胞，且行名为细胞名
# > head(metadata[,17:21])
#                                     dataset RNA_snn_res.0.2 RNA_snn_res.0.3
# AAACCTGAGAAGGACA-1-SKN8090579_1 science2021               4               3
# AAACCTGAGCACCGTC-1-SKN8090579_1 science2021               6               5
# AAACCTGAGGATGGAA-1-SKN8090579_1 science2021               7               8
# AAACCTGAGTCCATAC-1-SKN8090579_1 science2021               4               3
# AAACCTGCAAGTCTAC-1-SKN8090579_1 science2021               8               0
# AAACCTGCACGTGAGA-1-SKN8090579_1 science2021               7               8
#' @param cluster_col 以哪一列作为细胞分群标签
#' @param test_cluster 计算哪一个亚群的基因，取值为names(clust_markers_list)
#' @param clust_markers_list 亚群候选基因list，可来源于聚类后的seurat对象中的clust_markers_list，需要使用top_clust_markers函数处理，例如
# > clust_markers_list
# $`0`
#  [1] "CA2"      "KCNK7"    "SULT2B1"  "PRSS3"    "TMEM40"   "MAL2"    
#  [7] "CASP14"   "EPHX3"    "ELOB"     "KLK11"    "CD24"     "PDZK1IP1"
# $`1`
#  [1] "SERPINB2" "IGFBP3"   "SOX4"     "ANKRD37"  "ADM"      "EGLN3"   
#  [7] "HILPDA"   "PELI1"    "LAMB3"    "CDCP1"    "TNFAIP8"  "ANKLE2"  
#' @returnType list
#' @return 
# marker_auc，AUC最大的基因
# res_auc，全部输入基因的AUC矩阵
#' @author ZGX
# 
cell_anno_marker_auc <- function(seurat_obj_scaled=NULL, metadata=NULL, cluster_col=NULL, test_cluster=NULL, clust_markers_list=NULL){
  # 提取感兴趣基因
  test_genes <- clust_markers_list[[test_cluster]]
  # 提取亚群标签
  label_matrix <- metadata[, cluster_col, drop=FALSE]
  # 提取表达谱
  seurat_obj_scaled <- seurat_obj_scaled$RNA@scale.data
  seurat_obj_scaled <- seurat_obj_scaled[which(rownames(seurat_obj_scaled) %in% test_genes), ]
  seurat_obj_scaled <- t(seurat_obj_scaled)
  # 合并表达谱和标签
  test_matrix <- cbind(seurat_obj_scaled[rownames(label_matrix), ], label_matrix)
  # 转换标签
  test_label_tmp <- as.character(test_matrix[, cluster_col])
  test_label_tmp[which(test_label_tmp!=test_cluster)] <- "control"
  test_label_tmp[which(test_label_tmp==test_cluster)] <- "case"
  test_label_tmp <- as.numeric(gsub("case", "1", gsub("control", "0", test_label_tmp)))
  # 计算AUC
  res_auc_list <- list()
  for(predict_col in colnames(test_matrix)[-dim(test_matrix)[2]]){
    res_auc_list[[predict_col]] <- summary_AUC(test_label=test_label_tmp, predict_value=test_matrix[, predict_col], outprefix=NULL, out_PR=FALSE)
  }
  # 合并结果
  res_auc <- merge2df(res_auc_list)
  marker_auc <- as.character(res_auc[which.max(res_auc[,"AUC_ROC"]), ".id"])
  return(list(marker_auc=marker_auc, res_auc=res_auc))
}
