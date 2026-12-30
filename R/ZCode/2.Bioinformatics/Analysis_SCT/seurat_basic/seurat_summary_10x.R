#' @TODO 读取10X Genomics数据，构建Seurat对象，并输出基础统计信息
#' @param input_dir cellranger的输出目录中filtered_feature_bc_matrix目录的路径，例如"/your_path/patient_1/outs/filtered_feature_bc_matrix"
#' @param h5_file 如果是h5或h5ad文件，就给出该文件的路径
#' @param h5ad 如果是h5ad文件，则设置为TRUE
#' @param expr_file 如果是表达矩阵，就给出该文件的路径
#' @param proj_name 设定seurat对象的orig.ident
#' @param outfile_prefix 统计结果输出路径前缀
#' @param species 物种设置，支持c("human", "mouse")
#' @returnType Seurat Object
#' @return Seurat对象，以slot为单位，存储了很多信息。如下
# assays, A list of assays within this object
# meta.data, Cell-level meta data
# active.assay, Name of active, or default, assay
# active.ident, Identity classes for the current object
# graphs, A list of nearest neighbor graphs
# reductions, A list of DimReduc objects
# project.name, User-defined project name (optional)
# tools, Empty list. Tool developers can store any internal data from their methods here
# misc, Empty slot. User can store additional information here
# version, Seurat version used when creating the object
#
seurat_summary_10x <- function(input_dir=NULL, h5_file=NULL, h5ad=FALSE, expr_file = NULL, proj_name="my_proj", outfile_prefix=NULL, species="human"){
  library(Seurat)
  library(ggplot2)
  # 构建seurat对象
  seurat_object <- seurat_create(input_dir=input_dir, h5_file=h5_file, h5ad=h5ad, expr_file=expr_file, proj_name=proj_name)
  # 计算并输出QC数据
  seurat_qc_res <- seurat_qc(seurat_object=seurat_object, outfile_prefix=outfile_prefix, species=species)
  return(seurat_qc_res)
}

