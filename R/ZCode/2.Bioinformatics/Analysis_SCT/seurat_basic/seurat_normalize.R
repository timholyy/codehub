#' @TODO Seurat数据标准化
#' @description Seurat 标准化 + 高变基因 + ScaleData + PCA (+ 可选 JackStraw) + UMAP/TSNE。
#'   2026-12-31 合并自 CuiyeCode/TmpCode/seurat_normalize.R 的增强参数（npc / group.by / col / JackStraw_method /
#'   mean.cutoff / dispersion.cutoff / 高变基因散点图 / ElbowPlot / 调用 seurat_umap_tsne），
#'   不再硬依赖团队库的 color_fun3 / mkdir：col 默认 NULL（用 ggplot 默认色；若已加载团队库则自动用 color_fun3），
#'   若环境中没有 seurat_umap_tsne() 则退化为 RunUMAP()。
#' @param seurat_object Seurat对象，可由seurat_summary_10x或seurat_filter等得到
#' @param outfile_prefix 输出路径前缀
#' @param norm_method 标准化方法
#' @param select_method 特征基因选择方法
#' @param nfeatures 保留多少特征基因
#' @param vars.to.regress 需要回归校正的因素
#' @param parallel_method 并行计算的的调用方式
#' @param num_cores 并行计算调用的核心数
#' @param npc 选择的主成分数，默认20
#' @param col 绘图所用颜色，默认 NULL（若已 source 团队 lib 则用 color_fun3）
#' @param group.by 基于哪些因素分组，meta.data 的列名，默认 "orig.ident"
#' @param JackStraw_method 是否进行 JackStraw 分析，默认 FALSE
#' @param mean.cutoff FindVariableFeatures 的均值截断，默认 c(0.1, 8)
#' @param dispersion.cutoff FindVariableFeatures 的离散度截断，默认 c(1, Inf)
  # sequential: Resolves futures sequentially in the current R process.
  # transparent: Resolves futures sequentially in the current R process and assignments will be done to the calling environment. Early stopping is enabled by default.
  # multisession: Resolves futures asynchronously (in parallel) in separate R sessions running in the background on the same machine.
  # multicore: Resolves futures asynchronously (in parallel) in separate forked R processes running in the background on the same machine. Not supported on Windows.
  # multiprocess:(DEPRECATED) If multicore evaluation is supported, that will be used, otherwise multisession evaluation will be used.
  # cluster: Resolves futures asynchronously (in parallel) in separate R sessions running typically on one or more machines.
  # remote: Resolves futures asynchronously in a separate R session running on a separate machine, typically on a different network.
  # Other package may provide additional evaluation strategies.
  # Notably, the future.batchtools package implements a type of futures that will be resolved via job schedulers that are typically available on high-performance compute (HPC) clusters,
  # e.g. LSF, Slurm, TORQUE/PBS, Sun Grid Engine, and OpenLava.
  # To "close" any background workers (e.g. multisession), change the plan to something different; plan(sequential) is recommended for this.
#
#' @returnType Seurat Object
#' @return
#
#' @author ZGX
#
seurat_normalize <- function(seurat_object=NULL, outfile_prefix=NULL, norm_method = "LogNormalize",
  select_method = "vst", nfeatures = 2000, vars.to.regress ="percent.mito", parallel_method="multicore", num_cores=8,
  npc = 20, col = NULL, group.by = "orig.ident", JackStraw_method = FALSE,
  mean.cutoff = c(0.1, 8), dispersion.cutoff = c(1, Inf)){
  if(!is.null(outfile_prefix)) dir.create(dirname(outfile_prefix), recursive = TRUE, showWarnings = FALSE)
  if(is.null(col) && exists("color_fun3")) col <- get("color_fun3", envir = globalenv())
  library(Seurat)
  library(ggplot2)
  # 用于并行计算
  library(future)
  suppressMessages(library(patchwork))
  # 设置使用的内存
  options(future.globals.maxSize= 50000*1024^2)
  # 50000MB*1024^2
  # Error in getGlobalsAndPackages(expr, envir = envir, globals = globals) :
  # The total size of the 16 globals that need to be exported for the future expression (‘FUN()’) is 2.55 GiB.
  # This exceeds the maximum allowed size of 500.00 MiB (option 'future.globals.maxSize').
  #
  # package seurat的以下函数可以通过future并行，从而加速
  # NormalizeData()
  # ScaleData()
  # JackStraw()
  # FindMarkers()
  # FindIntegrationAnchors()
  # FindClusters() - if clustering over multiple resolutions
  #
  # 启动并行计算
  if(!is.null(num_cores)){
    plan(parallel_method, workers = num_cores)
  }
  # 标准化
  seurat_object_norm <- NormalizeData(seurat_object, normalization.method = norm_method)
  # 提取高变异特征
  seurat_object_norm_vst <- FindVariableFeatures(seurat_object_norm, selection.method = select_method, nfeatures = nfeatures,
    mean.cutoff = mean.cutoff, dispersion.cutoff = dispersion.cutoff)
  # 高变异特征散点图
  top10 <- head(VariableFeatures(seurat_object_norm_vst), 10)
  plot1 <- VariableFeaturePlot(seurat_object_norm_vst)
  plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
  ggobj <- plot1 + plot2 + plot_layout(ncol = 2, guides = "collect") & theme(legend.position = "bottom")
  outfile_tmp <- paste0(outfile_prefix, ".", select_method, "_variable.FeaturesScatter.pdf")
  ggsave(filename=outfile_tmp, plot=ggobj, width=10, height=5)
  # 变量校正,例如线粒体比例
  vst_scaled <- ScaleData(object = seurat_object_norm_vst, vars.to.regress = vars.to.regress, features = rownames(seurat_object_norm_vst))
  # 根据提取的高变异特征进行主成分分析
  vst_scaled_pca <- RunPCA(object = vst_scaled,  npcs = 100, verbose = FALSE, features = VariableFeatures(vst_scaled))
  # 输出主成分plot 2D
  ggobj <- DimPlot(vst_scaled_pca, reduction = "pca", cols = col, group.by = group.by)
  outfile_tmp <- paste0(outfile_prefix, ".", select_method, "_scaled_pca.pdf")
  ggsave(filename=outfile_tmp, plot=ggobj, width=6, height=5)
  # 识别显著的主成分
  # 首先对PC进行随机扰动
  # Randomly permutes a subset of data, and calculates projected PCA
  #    scores for these 'random' genes. Then compares the PCA scores for
  #    the 'random' genes with the observed PCA scores to determine
  #    statistical signifance. End result is a p-value for each gene's
  #    association with each principal component.
  options(future.rng.onMisuse = "ignore")
  if(JackStraw_method){
    pca_JackStraw <- JackStraw(vst_scaled_pca, num.replicate = 100, dims = (npc + 10))
    # 其次计算PC的显著性
    pca_JackStraw <- ScoreJackStraw(pca_JackStraw, dims = 1:(npc + 10))
    # 输出PC显著性水平
    ggobj_JackStrawPlot <- JackStrawPlot(pca_JackStraw, dims = 1:(npc + 10))
    # Seurat应用JackStraw随机抽样构建一个特征基因与主成分相关性值的背景分布，选择富集特征基因相关性显著的主成分用于后续分析。
    # 对大的数据集，这一步计算会比较慢，有时也可能不会找到合适的临界点。
    # 建议通过ElbowPlot来选，找到拐点或使得所选PC包含足够大的variation了 (80%以上)，便合适。
    # 然后再可以在这个数目上下都选几个值试试，最好测试的时候往下游测试些，越下游越好，看看对结果是否有影响。
    # 另外一个方式可以是根据与各个主成分相关的基因的GSEA功能富集分析选择合适的主成分 (一文掌握GSEA，超详细教程)。
    # 一般选择7-12都合适。实际分析时，可以尝试选择不同的值如10, 15或所有主成分，结果通常差别不大。
    # 但如果选择的主成分比较少如5等，结果可能会有一些变化。
    # 另外要注意：PCA图的长宽比应该与各个维度的特征值的比值一致。因为特征值反应各个主成分所解释的原始数据的变异度（方差），
    # 需要保证在不同的主成分轴上，解释的单位长度相同，所以长宽比也要有讲究。
    # 如果用基于ggplot2的工具绘图，加一个coord_fixed(1)即可。
    outfile_tmp <- paste0(outfile_prefix, ".pca_JackStraw.pdf")
    ggsave(filename=outfile_tmp, plot=ggobj_JackStrawPlot, width = 8, height = 6)
    res_seurat_obj <- pca_JackStraw
  }else{
    res_seurat_obj <- vst_scaled_pca
  }
  ggobj_ElbowPlot <- ElbowPlot(res_seurat_obj, ndims = (npc + 20))
  outfile_tmp <- paste0(outfile_prefix, ".pca_ElbowPlot.pdf")
  ggsave(filename=outfile_tmp, plot=ggobj_ElbowPlot, width = 6, height = 5)
  # 基于PCA结果计算UMAP和TSNE的结果
  if(exists("seurat_umap_tsne", mode = "function")){
    res_seurat_obj <- seurat_umap_tsne(
      seurat_object = res_seurat_obj, outfile_prefix = outfile_prefix,
      npc = npc, col = col, reduction = "pca", group.by = group.by
    )
  }else{
    res_seurat_obj <- RunUMAP(res_seurat_obj, dims = 1:npc, verbose = FALSE)
  }
  plan("sequential")
  return(res_seurat_obj)
}
