#' @TODO 绘制KEGG通路图
#' @param inputData
# 数值型向量，名字为基因ID。或输入数值型矩阵，行名为基因ID。
# 当输入矩阵时，每个基因的节点将分块显示，数量等于样本数，即矩阵的列数。
# 例如，输入三列的矩阵，则基因节点等分为三列，里面填充的颜色对应三个样本，
# 从左到右为第一至第三样本对应的值。
#' @param pathwayId:
# 输入通路ID的字符串，注意只输入数字部分/b
# 例如，画 hsa04110 通路时，输入 "04110"
#' @param species:
# 物种，人类的输入 "hsa"
#' @param keggNative:
# 画 KEGG 通路图的两种模式，默认值为 TRUE
# kegg.native=TRUE 时，使用 native KEGG view
# 该模式对 KEGG 官方提供的 png 图，基于输入的 gene.data 进行修改，返回 png 图片
# kegg.native=FALSE 时，使用 Graphviz views for pathways.
# 该模式对 KEGG 官方提供的 png 图，基于输入的 gene.data 进行重构，返回 pdf 图片
# 注意 Graphviz views 返回的通路图中，节点标记的基因和官方的是不一样的，会基于 gene.data 进行修改
# 例如，Focal adhensin 这个通路，输入的 gene.data 中有 PGF 这个基因
# 那么 Graphviz views 将在基因节点上标记为 PGF，而不是 GF（官方原版和native KEGG view 都标记GF）
#' @param colKey
# 是否画出 color key
# 我认为只在输入 fold change 这种连续数值时需要，因此默认设为了 FALSE
#' @param expandNode:
# 是否将包含多个基因的节点展开，只对 graphviz 模式有效，默认 FALSE
# 展开后相关的基因节点会继承原有的调控关系
# 测试时，从未正确运行，总是返回如下错误：
# Error in combineKEGGnodes(node.data$component[[gn]], gR1, gn) :
#  Nodes 130, 132, 133 are not part of the graph!
# 因为暂时不用这个功能，因此没有究查问题原因
#' @param keggDir:
# KEGG 相关文件 (png, xml) 的存储位置，默认为当前路径 "."
# 如果没有，则从 KEGG 下载
# 因此，没有事先存储这些文件的话，使用的时候就只能去 admin 节点了
#' @param res:
# 分辨率，该参数只在 kegg.native=TRUE 时有效，默认300
#' @param outSuffix="myplot",
# 输出后缀，文件名将会是 "通路名.后缀.png/pdf"
# 例如 "hsa04010.myplot.png"
# 注意，如果输入的 gene.data 是矩阵的话，那么文件名还会额外添加 "multi" 后缀，例如
# hsa04010.myplot.multi.png
#' @Note
# 里面有一些可能比较有用的参数，因为暂时不用的原因，没有仔细看，暂列于下：
# discrete， 是否 gene.data or cpd.data 当作离散的值处理
# plot.data.gene, cols.ts.gene, 这两个应该涉及到返回的图中的颜色
#
#' @returnType
#' @return
#'
#' @author ZGX

KEGG_plot <- function(inputData=NULL, outDir=".", pathwayId="04010", species="hsa", keggNative=TRUE, expandNode=FALSE, res=600, outSuffix="myplot", keggDir=".", colKey=FALSE, width=7, height=7){
	library(pathview)
	# 获取当前工作空间，并切换到 outDir
	currentWorkSpace <- getwd()
	setwd(outDir)
	# 画图
	output <- pathview(gene.data=inputData, pathway.id=pathwayId, species=species, kegg.native=keggNative, res=res, out.suffix=outSuffix, kegg.dir=keggDir, plot.col.key=colKey, pdf.size=c(width, height))
	# 切换回初始的工作空间
	setwd(currentWorkSpace)
	return(output)
}

# 安装方法
# Simple way: install with Bioconductor installation script biocLite directly (this included all dependencies automatically too):
# source("http://bioconductor.org/biocLite.R")
# biocLite("pathview")
# Or a bit more complexer: install manually, but require dependence packages to be installed using Bioconductor first:
# source("http://bioconductor.org/biocLite.R")
# biocLite(c("Rgraphviz", "png", "KEGGgraph", "org.Hs.eg.db"))
# Then install pathview through R-forge: (R-forge installation may have problems sometimes.)
# install.packages("pathview",repos="http://R-Forge.R-project.org")


# 例子
# load("/sda/projects/lncTarPatternRes/S0.Data/lncTarList.RData")
# setwd("/sda/projects/lncTarPatternRes/S4.lncRNATarCancer")
# library(pathview)

# inputList <- lncTarList$HOTAIR[1:2]
# inputGenes <- sort(unique(unlist(strsplit(unlist(inputList), split=","))))
#
# allLengthVector <- matrix(NA, nrow=length(inputGenes), ncol=length(inputList))
# rownames(allLengthVector) <- inputGenes
#
#	involvedGenes <- unique(unlist(strsplit(inputList[[1]], split=",")))
#	allLengthVector[which(inputGenes %in% involvedGenes),1] <- 1
#	involvedGenes <- unique(unlist(strsplit(inputList[[2]], split=",")))
#	allLengthVector[which(inputGenes %in% involvedGenes),2] <- -1
#

#statePro <- rep(1,length(statePro))
#idSet <- c("04510", "04010", "04012","04151", "04915", "04520")
#pathwayId <- paste0("hsa", c("04510", "04010", "04012","04151", "04915", "04520"))
#
#for(i in 2:length(idSet)){
#	pv.out1 <- pathview(gene.data=allLengthVector, pathway.id=idSet[i], out.suffix="myplot", species="hsa", kegg.native=TRUE)
#	pv.out2 <- pathview(gene.data=allLengthVector, pathway.id=idSet[i], out.suffix="myplot", species="hsa", kegg.native=FALSE)
#	pv.out3 <- pathview(gene.data=allLengthVector, pathway.id=idSet[i], out.suffix="myplot_expand", species="hsa", kegg.native=FALSE, expand.node=TRUE)
#}
#
#proTar <- unique(unlist(strsplit(inputList[[1]], split=",")))
#enhTar <- unique(unlist(strsplit(inputList[[2]], split=",")))
#for(i in 1:length(pathwayId)){
#	pathGenes <- unlist(strsplit(pathwayArr[which(pathwayArr[,1]==pathwayId[i]),3]	,split=","))
#	print(length(which(pathGenes %in% proTar)))
#}
#pathGenes <- unlist(strsplit(pathwayArr[which(pathwayArr[,1]==pathwayId[i]),3]	,split=","))
#enhTar[(which(enhTar %in% pathGenes))]
