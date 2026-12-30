#' @TODO 基于SingleR对单细胞数据的细胞分群进行注释
#' @param seurat_obj_clust 经过聚类分群的Seurat对象，可由seurat_cluster产生
#' @param ref_list 数据结构为list，内含SingleR可用的细胞注释参考数据，必须有名字，例如
# > names(ref_list)
# [1] "BP"   "HPCA"
# > ref_list
# $BP
# class: SummarizedExperiment 
# dim: 19859 259 
# metadata(0):
# assays(1): logcounts
# rownames(19859): TSPAN6 TNMD ... LINC00550 GIMAP1-GIMAP5
# rowData names(0):
# colnames(259): mature.neutrophil
#   CD14.positive..CD16.negative.classical.monocyte ...
#   epithelial.cell.of.umbilical.artery.1
#   dermis.lymphatic.vessel.endothelial.cell.1
# colData names(2): label.main label.fine
#
# $HPCA
# class: SummarizedExperiment 
# dim: 19363 713 
# metadata(0):
# assays(1): logcounts
# rownames(19363): A1BG A1BG-AS1 ... ZZEF1 ZZZ3
# rowData names(0):
# colnames(713): GSM112490 GSM112491 ... GSM92233 GSM92234
# colData names(2): label.main label.fine
#
# library(celldex)
# hpca.se <- HumanPrimaryCellAtlasData()
# ref_list[["HPCA"]] <- hpca.se
#' @param cluster_res_name 使用seurat_obj_clust聚类结果的名字，该命令可通过Seurat对象meta.data查看，例如：
# > names(seurat_obj_clust@meta.data)
#  [1] "orig.ident"          "nCount_RNA"          "nFeature_RNA"       
#  [4] "percent.mito"        "percent.HB"          "exprs_HBB"          
#  [7] "exprs_HBA2"          "RNA_snn_res.0.1"
#
# cluster_res_name="RNA_snn_res.0.1"
# > head(seurat_obj_clust@meta.data[[cluster_res_name]])
# [1] 3 2 9 3 3 1
# Levels: 0 1 2 3 4 5 6 7 8 9 10 11 12
# 可以看到该seurat对象中的细胞一共有13个亚群
#'
#' @param labels 细胞注释参考数据中，哪一个元素存储了细胞类型的名字，例如
# > head(ref_list$HPCA[["label.main"]])
# [1] "DC" "DC" "DC" "DC" "DC" "DC"
#
#' @returnType Seurat Object
#' @return
#'
#' @author ZGX
# ref.se <- readr::read_rds(paste0(res_home, "0.prepare_data/RData/SingeR_ref.se.rds.gz"))
cell_anno_SingleR <- function(seurat_obj_clust=NULL, ref_list=NULL, cluster_res_name=NULL, labels="label.main"){
  library(Seurat)
  library(SingleR)
  # 提取表达矩阵
  my_data <- GetAssayData(seurat_obj_clust@assays$RNA, slot = "data")
  # 提取Seurat cluster
  seurat_clust <- as.character(seurat_obj_clust@meta.data[[cluster_res_name]])
  # 计算细胞注释， 对每一个reference进行计算
  for(ref_name in names(ref_list)){
    print(paste("Running for reference set:", ref_name))
    ref_data <- ref_list[[ref_name]]
    res_SingleR_Main <- SingleR(test=my_data, ref=ref_data, labels=ref_data[[labels]], method = "cluster", clusters=seurat_clust)
    # 转换结果数据格式
    res_SingleR_df <- as.data.frame(res_SingleR_Main)
    # 提取细胞注释信息
    clust_name_res <- res_SingleR_df[seurat_clust, "labels"]
    clust_name_res_detail <- paste(clust_name_res, seurat_clust, sep="_")
    # 存储
    res_name <- paste0("SingleR_", ref_name, ".", cluster_res_name)
    res_name_detail <- paste0("SingleR_", ref_name, "_detail.", cluster_res_name)
    seurat_obj_clust@meta.data[[res_name]] <- clust_name_res
    seurat_obj_clust@meta.data[[res_name_detail]] <- clust_name_res_detail
  }
  return(seurat_obj_clust)
}