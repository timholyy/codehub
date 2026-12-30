#' @TODO 绘制upset plot
#' @param  inputArr 输入区间注释矩阵，形如本函数返回的矩阵，data.frame，列名，行名
# 输入格式，形如
# chr10-80845881-80846025    1      1    0          0   0   0    0   0        0
# chr10-88973357-88973527    1      1    0          0   0   0    0   1        0
# chr10-91620473-91620724    1      1    0          0   0   0    1   0        1
#' @param  inputRegions 输入区间
#' @param  sourceRegionList 区间集合list，例如list(enh=enhRegions, pro=proRegions, rep=repeats, intron=intron, exon=exon)
#' @param  outfile 输出文件
#' @param  outType 输出文件类型， 目前只支持pdf
#' @param  nsets 输出多少个source区间的图，默认全输出
#' @param  sets 输出具体哪些搜索区间， 例如 c("enh", "pro")
#' @returnType data.frame
#' @return 区间overlap矩阵，行为inputRegions name，列为与source区间的交集，如果有overlap标记为1，否则为0
# name Gene Intron Exon Intergenic UTR pro rmsk enh enh_HMEC
# chr10-1081621-1081881    1      1    1          0   0   1    0   0        0
# chr10-13816141-13816341    1      1    0          0   0   0    0   0        1
# chr10-78953998-78954258    1      1    0          0   0   0    0   0        0
# chr10-80845881-80846025    1      1    0          0   0   0    0   0        0
# chr10-88973357-88973527    1      1    0          0   0   0    0   1        0
# chr10-91620473-91620724    1      1    0          0   0   0    1   0        1
#'
#' @author ZGX
upsetPlot <- function(inputArr=NULL, inputRegions=NULL, sourceRegionList=NULL, outfile=NULL, sets=NULL){
	# 构建绘图矩阵
	if(is.null(inputArr)){
		# 获取input区间与source区间集合的overlaps
		overlapsList <- lapply(sourceRegionList, overlapRegion, knownRegion=inputRegions)
		# 提取与source区间重叠的input区间索引
		overlapIdxList <- lapply(overlapsList, function(x){
			unique(x$Sindex)
		})
		inputArr <- matrix(0, ncol=length(sourceRegionList)+1, nrow=dim(inputRegions)[1])
		inputArr <- as.data.frame(inputArr)
		colnames(inputArr) <- c("name", names(sourceRegionList))
		# 第一列为区间名字，形如"chr10-100374391-100374778"
		regionId <- apply(inputRegions, 1, function(x){paste(trimws(as.character(x[1:3])), collapse="-")})
		inputArr[,"name"] <- regionId
		# 填充后几列source区间重叠注释，有重叠记为1，否则为0
		for(i in 1:length(overlapIdxList)){
			exIdx <- overlapIdxList[[i]]
			if(length(exIdx)>0)
				inputArr[exIdx,(i+1)] <- 1
		}
		if(is.null(sets)){
			sets <- names(sourceRegionList)
		}
	}else{
		if(is.null(sets)){
			sets <- colnames(inputArr)
		}
	}
	# upset默认展示5个元素的overlap
	nsets <- length(sets)
	print("Drawing for following features: ")
	print(sets)
	# load libraries
	# library(plyr)
	# library(reshape2)
	library(UpSetR)
	upset_obj <- upset(inputArr, nsets=nsets, sets=sets, sets.bar.color="lightgrey", main.bar.color="lightgrey")
	# sets.bar.color 右侧barplot的颜色
	# main.bar.color 上侧barplot的颜色
	pdf(outfile)
	print(upset_obj)
	dev.off()
	return(inputArr)
}
