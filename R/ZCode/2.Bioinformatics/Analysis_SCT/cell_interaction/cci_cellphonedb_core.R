#' @TODO 基于cellphonedb识别细胞互作
#' @param seurat_obj 聚类后的seurat对象
#' @param outdir 输出目录，注意把最后的"/"写全，例如"/your_path/res/cell_communication_res/"
#' @param cluster_col 以哪一列作为细胞分群标签
#' @returnType character
#' @return 运行命令
#
#' @author ZGX
# 
cci_cellphonedb_core <- function(seurat_obj=NULL, outdir=NULL, cluster_col=NULL, gene_identifiers="gene_name", run_cmd=FALSE, threads=128, database="~/.cpdb/releases/v2.0.0/cellphone.db"){
  # 提取数据
  count_matrix <- (seurat_obj@assays$RNA@data)
  count_matrix <- count_matrix[intersect(rownames(count_matrix), ex_genes), ]
  count_matrix <- data.frame(Gene=rownames(count_matrix), count_matrix)
  meta_matrix <- seurat_obj@meta.data[, cluster_col, drop=FALSE]
  meta_matrix <- data.frame(Cell=rownames(meta_matrix), meta_matrix)
  meta_matrix[,1] <- gsub("-", ".", meta_matrix[,1])
  # 输出
  cpdb_counts_file <- paste0(outdir, "cpdb_counts.txt")
  cpdb_meta_file <- paste0(outdir, "cpdb_meta.txt")
  write.table(count_matrix, cpdb_counts_file, row.names=FALSE, sep='\t')
  write.table(meta_matrix, cpdb_meta_file, row.names=FALSE, sep='\t')
  # 设置运行命令
  runcmd_str <- paste("cd", outdir)
  runcmd_str <- c(runcmd_str, 
    paste("cellphonedb method statistical_analysis  cpdb_meta.txt  cpdb_counts.txt  --counts-data=gene_name --threads", threads),
    "cellphonedb plot dot_plot --output-name cellphonedb_dot_plot.pdf",
    "cellphonedb plot heatmap_plot cpdb_meta.txt")
  if(run_cmd){
    for(i in 1:length(runcmd_str)){
      system(runcmd_str[i])
    }
  }
  return(runcmd_str)
}

# https://github.com/Teichlab/cellphonedb/blob/master/Docs/RESULTS-DOCUMENTATION.md
# P-value (pvalues.txt), Mean (means.txt), Significant mean (significant_means.txt)

#     id_cp_interaction: Unique CellPhoneDB identifier for each interaction stored in the database.
#     interacting_pair: Name of the interacting pairs separated by “|”.
#     partner A or B: Identifier for the first interacting partner (A) or the second (B). It could be: UniProt (prefix simple:) or complex (prefix complex:)
#     gene A or B: Gene identifier for the first interacting partner (A) or the second (B). The identifier will depend on the input user list.
#     secreted: True if one of the partners is secreted.
#     Receptor A or B: True if the first interacting partner (A) or the second (B) is annotated as a receptor in our database.
#     annotation_strategy: Curated if the interaction was annotated by the CellPhoneDB developers. Otherwise, the name of the database where the interaction has been downloaded from.
#     is_integrin: True if one of the partners is integrin.
#     rank: Total number of significant p-values for each interaction divided by the number of cell type-cell type comparisons. (Only in significant_means.txt)
#     means: Mean values for all the interacting partners: mean value refers to the total mean of the individual partner average expression values in the corresponding interacting pairs of cell types. If one of the mean values is 0, then the total mean is set to 0. (Only in mean.txt)
#     p.values: p-values for the all the interacting partners: p.value refers to the enrichment of the interacting ligand-receptor pair in each of the interacting pairs of cell types. (Only in pvalues.txt)
#     significant_mean: Significant mean calculation for all the interacting partners. If p.value < 0.05, the value will be the mean. Alternatively, the value is set to 0. (Only in significant_means.txt)

# Importantly, the interactions are not symmetric. Partner A expression is considered on the first cluster, and partner B expression is considered on the second cluster. In other words:

#     clusterA_clusterB = clusterA expressing partner A and clusterB expressing partner B.
#     clusterA_clusterB and clusterB_clusterA values will be different.

# Deconvoluted (deconvoluted.txt)

#     gene_name: Gene identifier for one of the subunits that are participating in the interaction defined in “means.csv” file. The identifier will depend on the input of the user list.
#     uniprot: UniProt identifier for one of the subunits that are participating in the interaction defined in “means.csv” file.
#     is_complex: True if the subunit is part of a complex. Single if it is not, complex if it is.
#     protein_name: Protein name for one of the subunits that are participating in the interaction defined in “means.csv” file.
#     complex_name: Complex name if the subunit is part of a complex. Empty if not.
#     id_cp_interaction: Unique CellPhoneDB identifier for each of the interactions stored in the database.
#     mean: Mean expression of the corresponding gene in each cluster.
