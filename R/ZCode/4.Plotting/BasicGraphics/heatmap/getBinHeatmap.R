## 对数据进行总体的summary
# margins: numeric vector of length 2 containing the margins (see
#           ‘par(mar= *)’) for column and row names, respectively.
## 画热图
getBinHeatmap <- function(binMatrix, fileName, colors=c("white", "steelblue"), width=7, height=7, margins=c(10,10)){
    library(gplots)
    pdf(fileName, width=width, height=height)
    # 1-0矩阵的热土
    rankIdx1 <- which(rowSums(binMatrix)>0)
    rankIdx2 <- setdiff(1:dim(binMatrix)[1], rankIdx1)
    rankIdx <- c(rankIdx1, rankIdx2)
    binMatrix.sort <- binMatrix[rankIdx,]
    binMatrixDist <- dist(binMatrix.sort, method="binary")
    binMatrixCluster <- hclust(binMatrixDist, method="complete")
    binMatrix.sort <- binMatrix.sort[binMatrixCluster$order,]
    # par(mar=c(2,2,7,2))
    tt1 <- heatmap.2(binMatrix.sort, Rowv=FALSE, Colv=FALSE, dendrogram="none", col=colors, scale="none", trace="none", na.color="gray", margins=margins)
    dev.off()
    return(tt1)
}
