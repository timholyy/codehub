#' @TODO 计算并输出基础统计信息
#' @param seurat_object 输入seurat对象
#' @param outfile_prefix 统计结果输出路径前缀
#' @param species 物种 c("human", "mouse")
#'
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
seurat_qc <- function(seurat_object=NULL, outfile_prefix=NULL, species="human"){
  library(Seurat)
  library(ggplot2)
  # 计算匹配到线粒体基因组的reads占比
  print("Calculating features for quality control ...")
  # 线粒体reads起始前缀
  mito_pattern <- "^MT-"
  # 人类血液常见红细胞基因
  HB.genes_total <- c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ") 
  if(species=="mouse"){
    mito_pattern <- "^mt-"
    # 人类血液常见红细胞基因
    HB.genes_total <- c("Hbb-bs") 
  }
  # 计算线粒体reads比例
  seurat_object[["percent.mito"]] <- PercentageFeatureSet(seurat_object, pattern = mito_pattern)/100
  # The percentage of reads that map to the mitochondrial genome
  # Low-quality / dying cells often exhibit extensive mitochondrial contamination.
  # We calculate mitochondrial QC metrics with the PercentageFeatureSet function, which calculates 
  # the percentage of counts originating from a set of features.
  # We use the set of all genes starting with MT- as a set of mitochondrial genes.
  # 计算匹配到红细胞基因的reads占比
  matrix_genes <- rownames(seurat_object@assays$RNA)
  HB_idx <- na.omit(match(HB.genes_total, matrix_genes))
  HB.genes <- matrix_genes[HB_idx]
  # HB.genes <- HB.genes[!is.na(HB.genes)]
  seurat_object[["percent.HB"]] <- PercentageFeatureSet(seurat_object, features=HB.genes)/100
  # 提取关键红细胞基因的表达
  # data_expr <- seurat_object$RNA@data
  # if(species=="mouse"){
  #   exprs_HBB <- as.numeric(data_expr[which(rownames(data_expr)=="Hbb-bs"),])
  #   seurat_object[["exprs_HBB"]] <- exprs_HBB
  # }
  # if(species=="human"){
  #   exprs_HBB <- as.numeric(data_expr[which(rownames(data_expr)=="HBB"),])
  #   exprs_HBA2 <- as.numeric(data_expr[which(rownames(data_expr)=="HBA2"),])
  #   seurat_object[["exprs_HBB"]] <- exprs_HBB
  #   seurat_object[["exprs_HBA2"]] <- exprs_HBA2
  # }
  
  # Show QC metrics for the first 5 cells
  print(head(seurat_object@meta.data, 5))
  # > head(seurat_object@meta.data, 5)
  #                    orig.ident nCount_RNA nFeature_RNA percent.mito percent.HB
  # AAACCTGAGAAGGCCT-1   proj_pso        362          246    4.1436464          0
  # AAACCTGAGATGAGAG-1   proj_pso        358          228    0.5586592          0
  # AAACCTGAGCAATATG-1   proj_pso      18981         4503    5.5213108          0
  # AAACCTGAGCAGGTCA-1   proj_pso      27048         4915    3.9337474          0
  # AAACCTGAGCTAAGAT-1   proj_pso       8408         2222    4.9952426          0
  nCount_RNA_mid <- median(seurat_object@meta.data$nCount_RNA, na.rm=TRUE)
  nFeature_RNA_mid <- median(seurat_object@meta.data$nFeature_RNA, na.rm=TRUE)
  print(paste("Median of nCount_RNA is", nCount_RNA_mid))
  print(paste("Median of nFeature_RNA is", nFeature_RNA_mid))

  # 绘制QC metrics统计信息 -- 各个指标的小提琴图
  print("Ploting features for quality control ...")
  outfile_tmp <- paste0(outfile_prefix, ".metrics.VlnPlot.pdf")
  metrics_shown <- c("nFeature_RNA", "nCount_RNA", "percent.mito", "percent.HB")
  ggobj <- VlnPlot(seurat_object, features=metrics_shown, pt.size=0, log=FALSE, ncol=2)
  ggsave(filename=outfile_tmp, plot=ggobj, width=7, height=7)

  # 绘制QC metrics散点图 -- feature1是X轴,feature2是Y轴
  outfile_tmp <- paste0(outfile_prefix, ".metrics.FeatureScatter.pdf")
  plot_tmp1 <- FeatureScatter(seurat_object, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
  plot_tmp2 <- FeatureScatter(seurat_object, feature1 = "nCount_RNA", feature2 = "percent.mito")
  plot_tmp3 <- FeatureScatter(seurat_object, feature1 = "nCount_RNA", feature2 = "percent.HB")
  plot_tmp4 <- FeatureScatter(seurat_object, feature1 = "nFeature_RNA", feature2 = "percent.mito")
  plot_tmp5 <- FeatureScatter(seurat_object, feature1 = "nFeature_RNA", feature2 = "percent.HB")
  plot_tmp6 <- FeatureScatter(seurat_object, feature1 = "percent.mito", feature2 = "percent.HB")
  ggobj <- CombinePlots(plots=list(plot_tmp1, plot_tmp2, plot_tmp3, plot_tmp4, plot_tmp5, plot_tmp6), ncol=3)
  ggsave(filename=outfile_tmp, plot=ggobj, width = 10.5, height =7)
  return(seurat_object)
}

