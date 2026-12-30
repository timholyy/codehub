#' @TODO 针对一致性聚类(getConsensusCluster.R)的结果进行可视化
#' @param input_matrix 输入给getConsensusCluster函数，进行一致性聚类的数值型矩阵
# > head(input_matrix[,1:10])
#        P175489 P175711 P176525 P178412 P178414 P178901 P179118 P179500 P180599
# A24          1       0       0       0       1       1       0       1       1
# A02          0       1       0       0       1       0       1       1       0
# A03          1       1       1       1       0       1       1       0       1
# A01          0       0       1       0       0       0       0       0       0
# A01A03       0       0       1       0       0       0       0       0       0
# A01A24       0       0       0       0       0       0       0       0       0
#' @param cc_res_list 一致性聚类的结果，由getConsensusCluster函数返回
#' @param outfile 输出文件路径
#' @param sub_feat 选定一部分特征进行可视化
#' @param optK 最优聚类数，如果设置为NULL，将基于cc_res_list$optK进行提取
#' @returnType 
#' @return 
#'
#' @author ZGX
#
visual_cc_res <- function(input_matrix=NULL, cc_res_list=NULL, outfile=NULL, sub_feat=NULL, optK=NULL, distance="pearson"){
  sample_names <- colnames(input_matrix)
  # 是否选定一部分特征进行可视化
  if(!is.null(sub_feat)){
    input_matrix <- input_matrix[sub_feat, ]
  }
  # 是否指定optK
  if(is.null(optK)){
    optK <- cc_res_list$optK
  }
  # cc_res <- cc_res_list$res_ConsensusClusterPlus[[optK]]$consensusClass
  sample_cluster <- data.frame(cluster=cc_res_list$res_ConsensusClusterPlus[[optK]]$consensusClass)
  rownames(sample_cluster) <- sample_names
  # 离散型注释数据转换
  anno_dis_list <- getData_ComplexHeatmap(name=NULL, inputArr=sample_cluster, heatmap_cols=NULL, anno_cols_pal="Set1", anno_dis=TRUE, annoType="column")
  # 热图数据转换
  heatmap_data_list <- getData_ComplexHeatmap(name="value", inputArr=t(input_matrix), heatmap_cols=c("blue", "white", "red"), anno_cols_pal=NULL, anno_dis=FALSE, annoType=NULL)
  # 输出
  getComplexHeatmap(outfile=outfile, heatmap_data_list=heatmap_data_list,
      anno_dis_list=anno_dis_list, anno_barplot_list=NULL, anno_barplot_stack_list=NULL, anno_heatmap_list=NULL,
      column_order=NULL, column_split=NULL, cluster_rows=TRUE, cluster_columns=TRUE, clust_method=distance, 
      width=11, height=7) 
}