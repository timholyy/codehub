#' @TODO 利用DBSCAN算法删除噪声点。
#' @param seg.matrix.ratio 拷贝数矩阵。
#' @param dbscan.minPts 某点扫描半径范围内的样本点数大于等于MinPts，则该点为核心点。在筛选噪声点时该参数默认即可，主要用来绘制k-距离曲线。
#' @param dbscan.eps DBSCAN算法扫描半径，某点在该半径内无其他的点则将该点视为离群点。默认为k-距离曲线最小拐点值。
#' @param kNNdistplot.out K距离曲线输出路径。默认为NULL，不输出。
#' @returnType matrix
#' @return 过滤噪声点后的整型拷贝数矩阵。
#'
#' @author JZD
noise.filter <- function(seg.matrix.ratio = NULL, dbscan.minPts = 4, dbscan.eps = NULL, kNNdistplot.out = NULL){
  library(dbscan)
  # 数据包含的细胞数量
  # Date:  Thu Apr 25 9:12:39 2019 ------------------------------
  # Author: ZGX ; Descrp: 添加细胞数目统计
  cellNum_init <- dim(seg.matrix.ratio)[1]
  # 观察近邻距离分布
  if(!is.null(kNNdistplot.out)){
    pdf(kNNdistplot.out)
    kNNdistplot(seg.matrix.ratio, k = dbscan.minPts)
    dev.off()
  }
  library(dplyr)
  # KNN距离拐点处值为dbscan.eps
  dbscan.eps <- ifelse(is.null(dbscan.eps),
                       kNNdist(seg.matrix.ratio, k = dbscan.minPts) %>% c %>% inflectionPoint,
                       dbscan.eps)
  # dbscan聚类
  cat("dbscan.eps: ", dbscan.eps, "\n")
  db <- dbscan(seg.matrix.ratio, eps = dbscan.eps, MinPts = dbscan.minPts)
  # 删除噪声点
  seg.matrix.ratio <- seg.matrix.ratio[db$cluster != 0, ]
  # Date:  Thu Apr 25 9:12:39 2019 ------------------------------
  # Author: ZGX ; Descrp: 添加细胞数目统计
  cellNum_filter <- dim(seg.matrix.ratio)[1]
  print(paste("Input", cellNum_init, "cells, ", "filter", (cellNum_init-cellNum_filter), "cells, ", "and resulting", cellNum_filter, "cells"))
  return(seg.matrix.ratio)
}
