#' @TODO 基于cellphonedb计算细胞间通讯
#' @param seurat_obj 经过聚类分群的Seurat对象，可由seurat_cluster产生
#' @param anno_col 基于Seurat对象meta.data的哪一列进行细胞分群，计算各个细胞群的细胞通讯
#' @param outdir 结果输出目录,必须是绝对路径且不能有~等符号，例如，/path/outdir/
#' @param gene_identifiers 表达谱使用的是基因name还是ID，可选的值包括ensembl | gene_name | hgnc_symbol
#' @param plot 是否画图
#' @param threads 并行计算的线程数
#' @param cellphonedb cellphonedb可执行文件的路径
#' @param database cellphonedb database路径
#' @returnType 
#' @return
#'
#' @author ZGX
# 

cell_communication <- function(seurat_obj=NULL, anno_col=NULL, outdir=NULL, gene_identifiers="gene_name", 
  plot=TRUE, threads=24, cellphonedb="cellphonedb", database="~/.cpdb/releases/v2.0.0/cellphone.db"){
  # 安装cellphonedb
  # conda install pandas=0.23.4
  # pip install scikit-learn==0.22
  # pip install CellPhoneDB
  # 初始化cellphonedb
  # cellphonedb database download
  # cellphonedb database list_local
  # 下载的database存储于该路径
  # ~/.cpdb/releases
  checkDir(outdir)
  # 提取表达数据
  count_matrix <- seurat_obj@assays$RNA@data
  count_matrix <- data.frame(gene_name=rownames(count_matrix), count_matrix, check.names=FALSE)
  # count_matrix <- as.data.frame(seurat_obj@assays$RNA@data)
  # 提取细胞注释数据
  meta_data <- seurat_obj@meta.data
  # meta_data <- as.data.frame(seurat_obj@meta.data)
  meta_data2 <- cbind(rownames(meta_data), meta_data[, anno_col, drop=FALSE])
  meta_data2 <- as.matrix(meta_data2)
  
  # 替换掉细胞注释中的空值
  unkown_cell_idx <- which(is.na(meta_data2[, anno_col]))
  if(length(unkown_cell_idx)>0){
    meta_data2[unkown_cell_idx, anno_col] <- "Unkown"
  }
  colnames(meta_data2) <- c("cell", "cell_type")
  # 写出数据
  outfile_matrix <- paste0(outdir, "cellphonedb_count.", anno_col, ".txt")
  outfile_meta <- paste0(outdir, "cellphonedb_meta.", anno_col, ".txt")
  write.table(count_matrix, outfile_matrix, sep='\t', quote=FALSE, row.names=FALSE, col.names=TRUE)
  write.table(meta_data2, outfile_meta, sep='\t', quote=FALSE, row.names=FALSE)
  # 设置cellphonedb计算命令
  analysis_cmd <- paste(cellphonedb, "method statistical_analysis")
  analysis_cmd <- paste(analysis_cmd, outfile_meta, outfile_matrix)
  analysis_cmd <- paste(analysis_cmd, paste0("--counts-data=", gene_identifiers))
  # --counts-data: [ensembl | gene_name | hgnc_symbol] Type of gene identifiers in the counts data
  analysis_cmd <- paste(analysis_cmd, paste0("--threads=", threads))
  analysis_cmd <- paste(analysis_cmd, paste0("--output-path=", outdir))
  analysis_cmd <- paste(analysis_cmd, paste0("--database=", database))
  # 运行cellphonedb
  analysis_res <- system(analysis_cmd)  

# py3) [liuh@cu05 res.0.1]$ ls ~/Projects/Liu-Psoriasis_single_cell/Res/4.cell_communication/pdf/res.0.1/
# cellphonedb_count.SingleR_BP_detail.txt  means.txt
# cellphonedb_meta.SingleR_BP_detail.txt   pvalues.txt
# deconvoluted.txt                         significant_means.txt



  # 设置cellphonedb绘图命令  --  dotplot
  dot_plot_cmd <- paste(cellphonedb, "plot dot_plot")
  dot_plot_cmd <- paste(dot_plot_cmd, paste0("--means-path=", outdir, "means.txt"))
  dot_plot_cmd <- paste(dot_plot_cmd, paste0("--pvalues-path=", outdir, "pvalues.txt"))
  dot_plot_cmd <- paste(dot_plot_cmd, paste0("--output-path=", outdir))
  dot_plot_cmd <- paste(dot_plot_cmd, "--output-name=dot_plot.pdf")
  # 设置cellphonedb绘图命令  --  heatmapplot
  heatmap_plot_cmd <- paste(cellphonedb, "plot heatmap_plot")
  heatmap_plot_cmd <- paste(heatmap_plot_cmd, outfile_meta)
  heatmap_plot_cmd <- paste(heatmap_plot_cmd, paste0("--pvalues-path=", outdir, "pvalues.txt"))
  heatmap_plot_cmd <- paste(heatmap_plot_cmd, paste0("--output-path=", outdir))
  heatmap_plot_cmd <- paste(heatmap_plot_cmd, "--count-name=heatmap_count.pdf")
  heatmap_plot_cmd <- paste(heatmap_plot_cmd, "--log-name=heatmap_log_count.pdf")
  heatmap_plot_cmd <- paste(heatmap_plot_cmd, "--count-network-name=count_network.txt")
  heatmap_plot_cmd <- paste(heatmap_plot_cmd, "--interaction-count-name=interactions_count.txt")
  if(plot){
    dot_plot_res <- system(dot_plot_cmd)
    heatmap_plot_res <- system(heatmap_plot_cmd)
    # 返回运行状态
    res_stat <- c(analysis_res, dot_plot_res, heatmap_plot_res)
    names(res_stat) <- c("analysis", "dot_plot", "heatmap_plot")
    return(res_stat)
  }else{
    # 返回运行状态
    res_stat <- c(analysis_res)
    names(res_stat) <- c("analysis")
    return(res_stat)
  }
}