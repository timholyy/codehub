## 对数据进行总体的summary




#输入上面返回的list
getHeatmap <- function(inputMatrix, fileName, Rowv=TRUE, Colv=TRUE, groupColors=NULL, scale=c("none","row", "column"), colorSpace=c("white", "steelblue")){
    library(gplots)
    colorShade <- colorRampPalette(colorSpace)
    pdf(fileName)
    if(is.null(groupColors)){
        results <- heatmap.2(inputMatrix, col=colorShade(32), scale=scale, trace="none", Rowv=Rowv, Colv=Colv, dendrogram="none", na.color="gray")

    }else{
        #hc <- hclust(dist(t(inputMatrix)))
        #dd.col <- as.dendrogram(hc)
        results <- heatmap.2(inputMatrix, col=colorShade(32), ColSideColors=groupColors, scale=scale, trace="none", Rowv=Rowv, Colv=Colv, dendrogram="none", na.color="gray")
    }
    dev.off()
    return(results)
}

