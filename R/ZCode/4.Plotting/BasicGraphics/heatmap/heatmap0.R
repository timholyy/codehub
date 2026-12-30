## 对数据进行总体的summary


## FUNCTION 3：绘制热图
heatmap0 <- function(pdf.file, expMatrix, colors, colColors, breaks=NULL, colsep=NULL, rowsep=NULL, sepcolor="white", sepwidth=c(0.01,0.01)){
	library(gplots);
	pdf(pdf.file);
	tt1 <- heatmap.2(expMatrix, Rowv=T, Colv=T,
	dendrogram="column", col=colors, scale="none", breaks=breaks,
	colsep=colsep, rowsep=rowsep, sepcolor=sepcolor, sepwidth=sepwidth,
	cexRow=1, cexCol=1, srtCol=50,
	# ColSideColors=colColors,
	trace="none", density.info="none", na.color="gray", keysize=1, key.title=NA)
	dev.off();
}
