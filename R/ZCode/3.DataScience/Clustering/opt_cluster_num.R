#' @TODO 基于NbClust中计算的30种指标，确定最佳的聚类数(Optimal number of clusters, k)
#' @param inputArr 输入数值型矩阵，数值型。可以为连续矩阵和离散矩阵。行为样本，列为特征，必须有行名和列名。例如：
# > head(inputArr)
#            feature_1   feature_2
# sample_1 -0.06264538  0.03981059
# sample_2  0.01836433 -0.06120264
# sample_3 -0.08356286  0.03411197
# sample_4  0.15952808 -0.11293631
# sample_5  0.03295078  0.14330237
# sample_6 -0.08204684  0.19803999
#' @param dist_method 计算距离的方法，默认为欧式距离。其他可选参见dist函数method参数。
#' @param tree_method 构建层次聚类树时类间距离计算方法，默认为ward.D2。其他可选参见hclust函数method参数。
#' @param search_space 指定聚类类数的搜索空间范围，默认为2:10。
#' @returnType list
#' @return 识别出的类别信息
#' sample_clusters 样本类别信息
#' cluster_prec 各类占过滤后的所有样本的比例
#‘ support_arr 支持最优k值的矩阵
#' cluster_indices 搜索空间中，各个k值的各种聚类评估指标
#'
#' @author ZGX
#
opt_cluster_num <- function(inputArr=NULL, dist_method="euclidean", tree_method="ward.D2", search_space=2:10){
    library(NbClust)
    res_NbClust <- NbClust(data=inputArr, diss=NULL, distance = dist_method, method = tree_method, 
        min.nc=min(search_space), max.nc=max(search_space), index = "alllong", alphaBeale = 0.1)

    # 构建返回list
    sample_clusters <- data.frame(Sample=rownames(inputArr), Cluster=paste0("c_", res_NbClust$Best.partition))
    cluster_prec <- table(sample_clusters$Cluster)
    cluster_indices <- res_NbClust$All.index
    support_arr <- res_NbClust$Best.nc
    res_list <- list(sample_clusters=sample_clusters, cluster_prec=cluster_prec, cluster_indices=cluster_indices, support_arr=support_arr)
    return(res_list) 
}
# 这个帖子发表了非常多的不同方法来进行最优k的识别
# https://en.wikipedia.org/wiki/Determining_the_number_of_clusters_in_a_data_set
# https://stackoverflow.com/questions/15376075/cluster-analysis-in-r-determine-the-optimal-number-of-clusters

# ================================================================================================
# 基于轮廓系数计算最佳的层次聚类的类数 -- silhouette
# 由于发现了R package NbClust
# The NbClust package provides 30 indices to determine the number of clusters in a dataset.
# 因此进行修改，之后使用NbClust的输出结果
# ==================================================================================================
#' @TODO 基于轮廓系数计算最佳的层次聚类的类数 -- silhouette
#' @param inputArr 输入数值型矩阵，数值型。可以为连续矩阵和离散矩阵。行为样本，列为特征，必须有行名和列名。例如：
#' head(inputArr)
#'                   1 2 3 4 5 6 7 8 9
#' MDC04_DCIS_061.bl 2 2 2 2 2 2 2 2 2
#' MDC04_DCIS_064.bl 1 1 1 1 1 1 1 1 1
#' MDC04_DCIS_069.bl 4 4 4 4 4 4 4 4 4
#' MDC04_DCIS_074.bl 3 3 3 3 3 3 3 3 3
#' @param dist_method 计算距离的方法，默认为欧式距离。其他可选参见dist函数method参数。
#' @param tree_method 构建层次聚类树时类间距离计算方法，默认为ward.D2。其他可选参见hclust函数method参数。
#' @param silhouette_space 指定聚类类数的搜索空间范围，默认为2:10。随后基于最大轮廓系数来自动地确定最佳类别数目
#' @param rm_cutoff 如果一个类别包含的样本数小于rm_cutoff，则在返回值中删除该类别以及该类别对应的样本。设置为NULL禁用该功能
#' @returnType list
#' @return 识别出的类别信息
#' inputArr 过滤后的输入矩阵
#' sample_clusters 样本类别信息
#' cluster_prec 各类占过滤后的所有样本的比例
#‘ sample_tree 层次聚类的树
#' silhouette_width 轮廓系数
#'
#' @author ZGX
#
# opt_cluster_num <- function(inputArr=NULL, dist_method="euclidean", tree_method="ward.D2", silhouette_space=2:10, rm_cutoff=2){
#     library(fpc)
#     # STEP 1: 构建层次聚类树
#     print("Calculating distance and cluster tree ...")
#     dist_arr <- dist(inputArr, method=dist_method[1])
#     # 构建层次聚类树
#     sample_tree <- hclust(dist_arr, method=tree_method[1])
#     # STEP 2: 确定分类数量
#     print("Calculating silhouette width ...")
#     # 遍历搜索空间(silhouette.space)，计算轮廓系数
#     silhouette_width <- sapply(silhouette_space, function(x, dist=dist_arr, inputTree=sample_tree){
#         cluster.stats(d=dist, clustering=cutree(inputTree, x))$avg.silwidth
#     })
#     # 基于最大轮廓系数，确定聚类数量
#     cluster_num <- which.max(silhouette_width) + 1
#     # STEP 4: 划分亚群。#' @TODO 基于轮廓系数计算最佳的层次聚类的类数 -- silhouette
#' @param inputArr 输入数值型矩阵，数值型。可以为连续矩阵和离散矩阵。行为样本，列为特征，必须有行名和列名。例如：
#' head(inputArr)
#'                   1 2 3 4 5 6 7 8 9
#' MDC04_DCIS_061.bl 2 2 2 2 2 2 2 2 2
#' MDC04_DCIS_064.bl 1 1 1 1 1 1 1 1 1
#' MDC04_DCIS_069.bl 4 4 4 4 4 4 4 4 4
#' MDC04_DCIS_074.bl 3 3 3 3 3 3 3 3 3
#' @param dist_method 计算距离的方法，默认为欧式距离。其他可选参见dist函数method参数。
#' @param tree_method 构建层次聚类树时类间距离计算方法，默认为ward.D2。其他可选参见hclust函数method参数。
#' @param silhouette_space 指定聚类类数的搜索空间范围，默认为2:10。随后基于最大轮廓系数来自动地确定最佳类别数目
#' @param rm_cutoff 如果一个类别包含的样本数小于rm_cutoff，则在返回值中删除该类别以及该类别对应的样本。设置为NULL禁用该功能
#' @returnType list
#' @return 识别出的类别信息
#' inputArr 过滤后的输入矩阵
#' sample_clusters 样本类别信息
#' cluster_prec 各类占过滤后的所有样本的比例
#‘ sample_tree 层次聚类的树
#' silhouette_width 轮廓系数
#'
#' @author ZGX
#
#     sample_clusters <- cutree(sample_tree, cluster_num)
#     # STEP 5: 删除少于rm_cutoff个样本的类
#     if(!is.null(rm_cutoff)){
#         rm_cluster_name <- which(table(sample_clusters)<rm_cutoff)
#         if(length(rm_cluster_name)>0){
#             filter_sample <- names(sample_clusters)[which(sample_clusters %in% rm_cluster_name)]
#             cat("Remove", length(filter_sample), "cell(s)", "\n")
#             inputArr <- inputArr[setdiff(rownames(inputArr), filter_sample), ]
#             sample_clusters <- sample_clusters[which(!sample_clusters %in% rm_cluster_name)]
#         }
#     }
#     # 对类别进行重命名
#     sample_clusters_renamed <- paste0("c_", sample_clusters)
#     names(sample_clusters_renamed) <- names(sample_clusters)
#     # STEP 6: 计算各类别在过滤后的样本中占所有样本的比例
#     cluster_prec <- table(sample_clusters_renamed)/length(sample_clusters_renamed)
#     # STEP 7: 整理输出
#     res_list <- list(inputArr=inputArr, sample_clusters=sample_clusters_renamed, cluster_prec=cluster_prec, sample_tree=sample_tree, silhouette_width=silhouette_width)
#     return(res_list)
# }



