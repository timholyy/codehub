#' @TODO 提取Cancer Hallmark基因集合，并分类
#' @param hallmark.gmt Cancer Hallmark基因集合
		# 该信息来源于
		# http://software.broadinstitute.org/gsea/downloads.jsp
		# h: hallmark gene sets
		# 目前版本 6.2 2019年05月09日星期四 09:12:16 GMT+0800 (CST)
#' @param anno cancer hallmark注释信息
		# 该信息来源于
		# The Molecular Signatures Database Hallmark Gene Set Collection. Cell Systems. 2015
		# Table 1. Summary of the Hallmark Gene Sets: Name, Process Category, Description, Number of Founder Sets, and Number of Genes It Contains
#' @returnType list
#' @return 分类后的Cancer Hallmark基因集合list
#'
#' @author ZGX

getCancerHallmark <- function(hallmark.gmt="/pub5/xiaoyun/BigData/IData/Hallmark.Collection/h.all.v6.2.symbols.gmt", anno="/pub5/xiaoyun/BigData/IData/Hallmark.Collection/hallmarkAnno"){
	# 读取cancer hallmark基因
	hallmarkData <- read.csv(hallmark.gmt, sep="\t", stringsAsFactors=FALSE, header=FALSE)
	# 获取每个hallmark条目对应的基因
	hallmarkGeneList <- lapply(1:nrow(hallmarkData), function(x){
	  geneIDs <- na.omit(hallmarkData[x, -c(1,2)])
	  res <- as.character(geneIDs)
		exIdx <- which(nchar(res)!=0)
		return(res[exIdx])
	})

	# 提取cancer hallmark注释信息
	hallmarkAnno <- read.table(anno, header=TRUE, sep="\t")
	hallmarkAnno[,1] <- toupper(as.character(hallmarkAnno[,1]))
	rownames(hallmarkAnno) <- toupper(as.character(hallmarkAnno[,1]))
	# 提取hallmark名字
	hallmarkNames <- as.character(hallmarkData[,1])
	hallmarkNames <- toupper(gsub("HALLMARK_", "", hallmarkNames))
	names(hallmarkGeneList) <- hallmarkNames
	# 基于hallmarkGeneList的顺序排序hallmark注释矩阵
	hallmarkAnno_sorted <- hallmarkAnno[hallmarkNames,]

	# sort(setdiff(hallmarkNames, as.character(hallmarkAnno[,1])))
	# sort(setdiff(as.character(hallmarkAnno[,1]), hallmarkNames))
	# 基于hallmark Process.Category分类
	hallmarkAnno_list <- split(hallmarkAnno_sorted, f=hallmarkAnno_sorted[,"Process.Category"])
	hallmarkGeneList_category <- list()
	for(i in 1:length(hallmarkAnno_list)){
		hallmarkNames_category <- as.character(hallmarkAnno_list[[i]][,"Hallmark.Name"])
		hallmarkGeneList_category[[i]] <- hallmarkGeneList[hallmarkNames_category]
	}
	names(hallmarkGeneList_category) <- names(hallmarkAnno_list)
	# which(names(hallmarkGeneList_category)=="REACTIVE_OXYGEN_SPECIES_PATHWAY")
	# REACTIVE_OXIGEN_SPECIES_PATHWAY
	return(hallmarkGeneList_category)
	# 确认顺序一致
	# all(hallmarkData[,1]==names(msigdb_genesets$"h.all"))
	# setdiff(names(msigdb_genesets$"h.all"), hallmarkData[,1])

	# 首字符大写函数
	# capwords <- function(s, strict = FALSE) {
	#   cap <- function(s) paste(toupper(substring(s, 1, 1)),
	#                            {s <- substring(s, 2); if(strict) tolower(s) else s},
	#                            sep = "", collapse = " " )
	#   sapply(strsplit(s, split = " "), cap, USE.NAMES = !is.null(names(s)))
	# }
	# 修改hallmark名字
	# hallmarkNames <- as.character(hallmarkData[,1])
	# hallmarkNames <- gsub("HALLMARK_", "", hallmarkNames)
	# hallmarkNames <- tolower(gsub("_", " ", hallmarkNames))
	# hallmarkNames <- capwords(hallmarkNames)
	# 为list命名
	# names(hallmarkGeneList) <- hallmarkNames
}
