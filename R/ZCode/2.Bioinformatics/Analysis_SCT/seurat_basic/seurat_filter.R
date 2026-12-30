#' @TODO 对读取到的单细胞数据进行质量控制
#' @param seurat_object Seurat对象，可由seurat_summary_10x得到
#' @param nFeature_RNA_cutoff 每个细胞中多少基因
#' @param nCount_RNA_cutoff 每个细胞中多少reads
#' @param doublet_cutoff doublet的阈值，保留小于该阈值的细胞
#' @param perc_mito_cutoff 每个细胞中线粒体reads占比
#' @param perc_HB_cutoff 每个细胞中红细胞reads占比
#' @param HB_gene_cutoff 每个细胞中红细胞基因表达阈值，保留小于该阈值的细胞
#
#' @returnType Seurat Object
#' @return 
#
#' @author ZGX
#
seurat_filter <- function(seurat_object=NULL, nFeature_RNA_cutoff=c(200, 6000), nCount_RNA_cutoff=c(300, 40000), 
  doublet_cutoff=0.15, perc_mito_cutoff=0.3, perc_HB_cutoff=0.2, HB_gene_cutoff=NULL){
  library(Seurat)
  library(ggplot2)
  # 统计基因和细胞数
  input_dim <- dim(seurat_object)
  print(paste("Input data matrix, genes:", input_dim[1], "and cells:", input_dim[2]))
  # 过滤基因数量 
  print("Filtering nFeature_RNA ...")
  seurat_object_filter <- subset(x = seurat_object, subset = nFeature_RNA > nFeature_RNA_cutoff[1])
  seurat_object_filter <- subset(x = seurat_object_filter, subset = nFeature_RNA < nFeature_RNA_cutoff[2])
  # 过滤total reads数
  seurat_object_filter <- subset(x = seurat_object_filter, subset = nCount_RNA > nCount_RNA_cutoff[1])
  seurat_object_filter <- subset(x = seurat_object_filter, subset = nCount_RNA < nCount_RNA_cutoff[2])
  # 过滤percent.mito
  seurat_object_filter <- subset(x = seurat_object_filter, subset = percent.mito >  -Inf & percent.mito < perc_mito_cutoff)
  # 过滤doublets
  # seurat_object_filter <- subset(x = seurat_object_filter, subset = scrublet_doublets == "False" )
  # seurat_object_filter <- subset(x = seurat_object_filter, subset = scrublet_doublet_scores < doublet_cutoff)
  # 通常来讲，doublets或者triplets是正常细胞mRNA的两倍及以上，所以要把这些细胞也要排除掉。
  # 建议通过boxplot观察之后，再设定阈值进行过滤。如果无法对数据进行观察，那么一般设置的阈值是10000和40000 mRNA。可以根据实验需要调整这个阈值
  # 在排除掉不符合要求的细胞之后，应该验证一下表达量大致是一个lognormal的分布
  # 过滤红细胞
  if(!is.null(perc_HB_cutoff)){
    seurat_object_filter <- subset(seurat_object_filter, subset = percent.HB < perc_HB_cutoff)
  }
  if(!is.null(HB_gene_cutoff)){
    seurat_object_filter <- subset(seurat_object_filter, subset = exprs_HBB < HB_gene_cutoff)
    seurat_object_filter <- subset(seurat_object_filter, subset = exprs_HBA2 < HB_gene_cutoff)
  }
  print("# ========================================================================================")
  print("Remained cell counts:")
  print(table(seurat_object_filter$orig.ident))
  print("# ========================================================================================")
  return(seurat_object_filter)
}





