#' @TODO 读取10X Genomics数据，构建Seurat对象
#' @param input_dir 输出文件
#' @param h5_file 如果是h5或h5ad文件，就给出该文件的路径
#' @param h5ad 如果是h5ad文件，则设置为TRUE
#' @param expr_file 如果是表达矩阵，就给出该文件的路径
#' @param proj_name 设定seurat对象的orig.ident
#' @param r_project 如果是R对象（已读入的表达矩阵/矩阵），就给出该对象（合并自 CuiyeCode/TmpCode 版本）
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
seurat_create <- function(input_dir=NULL, h5_file=NULL, h5ad=FALSE, expr_file = NULL, proj_name="my_proj", r_project=NULL){
  library(Seurat)
  library(ggplot2)
  library(data.table)
  # 构建matrix对象 
  print("Reading data for expression_matrix ...")
  expression_matrix <- NA
  if(!is.null(input_dir)){
    expression_matrix <- Read10X(data.dir=input_dir, gene.column=2, unique.features=TRUE, strip.suffix=FALSE)
  }else if(!is.null(h5_file)){
    if(h5ad){
      # expression_matrix <- ReadH5AD(file=h5_file, assay = "RNA", layers = "data", verbose = TRUE)
      library(SeuratDisk)
      h5seurat_file <- paste0(h5_file, ".h5seurat")
      Convert(h5_file, dest = h5seurat_file, overwrite = TRUE)
      expression_matrix <- LoadH5Seurat(h5seurat_file)
      # https://mojaveazure.github.io/seurat-disk/articles/convert-anndata.html
    }else{
      expression_matrix <- Read10X_h5(filename=h5_file, use.names = TRUE, unique.features = TRUE)
    }
  }else if(!is.null(expr_file)){
    expression_matrix <- fread(expr_file, header = TRUE)
    expression_matrix <- data.frame(row.names = expression_matrix$V1, expression_matrix[, -1], check.names = FALSE)
  }else if(!is.null(r_project)){
    expression_matrix <- r_project
  }
  # 构建seurat对象
  print("Creating seurat object for expression_matrix ...")
  seurat_object <- CreateSeuratObject(counts=expression_matrix, project=proj_name, assay="RNA", names.field=1, names.delim="_", min.cells=3, min.features=200, meta.data=NULL)
  return(seurat_object)
}
 
 
