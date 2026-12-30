#' @TODO 基于Monocle2和Seurat对象，对单细胞数据进行轨迹推断
#' @param seurat_obj Seurat对象，该数据需要经过数据过滤和标准化
#' @param downsample 是否向下抽样，每个组分抽多少
#' @param using_seurat_feat 是否使用seurat识别的特征基因，而不是重新识别
#
#' @returnType CellDataSet Object
#' @return 
#
#' @author ZGX
#
trajectory_monocle2 <- function(seurat_obj=NULL, using_seurat_feat=TRUE, downsample=NULL, downsample_ident=NULL){
  # R package monocle也是很强大的一个单细胞分析的工具集。Monocle主要包含三个类型的分析：
  # 1）聚类，分类，细胞计数。Monocle可以帮助你鉴定新的细胞类型
  # 2）构建单细胞轨迹。在发育、疾病以及整个生命过程里，细胞从一个状态转成另一个状态。Monocle可以帮助你发现这些转变
  # 3）差异表达分析
  # 从输入上来说，Monocle既可以处理相对表达值（比如FPKM或者TPM），也可以处理UMI counts。
  # Monocle还可以直接导入CellRanger处理得到的转录矩阵。
  # load_cellranger_matrix(cellranger_pipestance_path)
  # 值得注意的是，尽管Monocle可以用raw counts分析，但如果没有按照基因长度对counts进行标准化，它们将不会与表达值成正比，导致部分Monocle函数产生无意义的结果。因此如果没有UMI counts，建议使用FPKM或TPM值进行后续分析，而不是raw counts数。
  # 尽管函数monocle::importCDS宣称能够导入seurat object，但monocle 2.18.0版本的操作非常不方便，暂时不考虑该函数
  library(Seurat)
  library(monocle)
  library(VGAM)

  if(!is.null(downsample)){
    print(paste("Downsampling data for class column", downsample_ident, "..."))
    print(paste("Downsamping each class to", downsample, "..."))
    # Set identity classes
    Idents(object = seurat_obj) <- downsample_ident
    seurat_obj <- subset(seurat_obj, downsample=downsample)
  }
  # 准备数据
  data_sparse <- as(as.matrix(seurat_obj@assays$RNA@data), 'sparseMatrix')
  data_phenotype <- new('AnnotatedDataFrame', data = seurat_obj@meta.data)
  data_feature <- data.frame(gene_short_name = row.names(data_sparse), row.names = row.names(data_sparse))
  data_feature <- new('AnnotatedDataFrame', data = data_feature)
  # 构建monocle CellDataSet对象
  # 因为seurat对象已经进行了标准化，因此这里使用expressionFamily = uninormal()即可
  monocle_cds <- newCellDataSet(cellData=data_sparse, phenoData = data_phenotype, featureData = data_feature,
    lowerDetectionLimit = 0.5, expressionFamily = uninormal())
  # 一般来说，Monocle最适合转录本count数据，特别是UMI counts。
  # FPKM/TPM值通常是对数正态分布，而UMIs或counts计数最好使用负二项式来建模。
  # 以下为Monocle支持的数据分布
  # 分布函数： negbinomial.size()
  # 适用于： UMIs, Transcript counts from experiments with spike-ins or relative2abs(), raw read counts
  # 补充说明： Negative binomial distribution with fixed variance (which is automatically calculated by Monocle). 
  # Recommended for most users
  #
  # 分布函数： negbinomial()
  # 适用于： UMIs, Transcript counts from experiments with spike-ins or relative2abs, raw read counts 
  # 补充说明： Slightly more accurate than negbinomial.size(), but much, much slower. Not recommended 
  # except for very small datasets.
  #
  # 分布函数： tobit()
  # 适用于： FPKM, TPM
  # 补充说明： Tobits are truncated normal distributions. Using tobit() will tell Monocle to log-transform 
  # your data where appropriate. Do not transform it yourself.
  #
  # 分布函数： gaussianff()
  # 适用于： log-transformed FPKM/TPMs, Ct values from single-cell qPCR
  # 补充说明： If you want to use Monocle on data you have already transformed to be normally distributed, you can use 
  # this function, though some Monocle features may not work well.
    
    
  # 设定ordering_genes
  var_genes <- VariableFeatures(seurat_obj)
  if(!using_seurat_feat){
    # 使用monocle重新识别ordering_genes
  }
  monocle_cds <- setOrderingFilter(cds=monocle_cds, ordering_genes=var_genes)
  # print(dim(exprs(monocle_cds)))

  # 降维
  # reduce dimension - do not normalize or include pseudo count. Use monocle scaling
  monocle_cds_rd <- reduceDimension(monocle_cds, norm_method="none", reduction_method="DDRTree", 
    max_components=4, scaling=TRUE, verbose=TRUE, pseudo_expr=0)
  # First decide what you want to color your cells by
  # print(head(pData(monocle_cds_rd)))
  # order cells change colors and theta to match your plot
  monocle_cds_rd_ordered <- orderCells(monocle_cds_rd, reverse = TRUE)
  # save(monocle_cds_rd_ordered, file=paste0(res_home, "2.cell_trajectory/RData/monocle_cds_rd_ordered.RData"))
  return(monocle_cds_rd_ordered)
}                         

