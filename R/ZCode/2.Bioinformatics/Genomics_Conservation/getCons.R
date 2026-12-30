# #' @TODO 计算输入的基因组区间的保守性
# #' @param  gencodeAnno.gtf.gz 下载的GENCODE注释文件，gz文件即可，无需解压
# #' @param  extract 从该文件中提取什么信息，默认为gene，可选如下
# 	# > unique(resAnno[,3])
# 	# [1] gene           transcript     exon           CDS            start_codon
# 	# [6] stop_codon     UTR            Selenocysteine
# #' @returnType data.frame
# #' @return 基因注释信息
# #'
# #' @author ZGX
# #
# # =========================================================================================================================
# # 用不了了，回头再说
# # =========================================================================================================================
# #
# #' @TODO
# #' @param genome 支持 hg19, mm9
# #' @param method hg19支持三种保守性分数，mm9只支持phastCons

# # methodPath 取如下值，来计算三种保守性
# #"/pub5/xiaoyun/BigData/Evoluation/GERP/deal_RS"
# #"/pub5/xiaoyun/BioData/Conservation/hg19/phastCons"
# #"/pub5/xiaoyun/BioData/Conservation/hg19/phyloP"
# # 经过查找，理论上，人类的文件从这个目录中下载
# # ftp://hgdownload.soe.ucsc.edu/goldenPath/hg19/phastCons46way/vertebrate/
# #
# # 推测小鼠的文件也是类似的目录
# # ftp://hgdownload.soe.ucsc.edu/goldenPath/mm9/phastCons30way/vertebrate/
# # 注意，这个下载之后是wig文件，还需要进一步转换
# # wigToBigWig in.wig chrom.sizes out.bw
# # If the assembly <db> is hosted by UCSC, chrom.sizes can be a URL like
# # http://hgdownload.cse.ucsc.edu/goldenPath/<db>/bigZips/<db>.chrom.sizes
# #
# # cd ~/ex1T/LncRNATarPattern/Data.lncRNATarPattern/mus_data
# # axel -n10 http://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/wigToBigWig
# # axel -n10 http://hgdownload.cse.ucsc.edu/goldenPath/mm9/bigZips/mm9.chrom.sizes
# #
# getCons <- function(region=NULL, genome="hg19", colnames="score", method=c("phastCons", "phyloP", "GERP"), aggregate.function=mean, multicore=TRUE, ...){
#   library("GenomicRanges")
#   which.gr <- GRanges(Rle(region[,1]),IRanges(start=region[,2], end=region[,3], width=region[,3]-region[,2]+1),Rle(strand(region[,4])))
# 	#首先完成which.gr的过滤
# 	which.gr <- filterChrom(which.gr, genome=genome);
# 	if(length(which.gr) == 0){
# 		stop("并没有找到可以计算的有效区间！")
# 	}

# 	which.gr$xiaoyunName <- 1:length(which.gr)
#   methodPath <- ""
#   if(genome=="hg19"){
#     if(method[1]=="GERP")
#       methodPath <- "/pub5/xiaoyun/BigData/Evoluation/GERP/deal_RS"
#     if(method[1]=="phastCons")
#       methodPath <- "/pub5/xiaoyun/BioData/Conservation/hg19/phastCons"
#     if(method[1]=="phyloP")
#       methodPath <- "/pub5/xiaoyun/BioData/Conservation/hg19/phyloP"
#   }
#   if(genome=="mm9"){
#     if(method[1]=="phastCons")
#       methodPath <- "/pub6/temp/lncRNATarPattern/revising20180310/mus_data/data_raw/phastCons"
#   }

#   bwfiles <- list.files(methodPath, pattern=".bw$", full.names=TRUE)

# 	#取出which.gr中所涉及的染色体名字
# 	temp <- split(which.gr, as.character(seqnames(which.gr)));

# 	t.results <- list(NULL);
# 	#for each chromosome
# 	for(i in 1:length(temp)){
# 		if(length(temp[[i]]) == 0){
# 			next;
# 		}
# 		t.name <- names(temp)[i];

# 		#find the exact file corresponding to the chrosomome
# 		t.file <- bwfiles[grep(paste(t.name, "\\.", sep=""), bwfiles)];
# 		#only return keey the selected chrosomome
# 		t.gr <- filterChrom(temp[[i]], keepChrs=t.name, genome=genome);

# 		t.results[[i]] <- queryBW(t.file, t.gr, colnames=colnames, aggregate.function=aggregate.function, multicore=multicore, ...)
# 		t1 <- colnames(values(t.results[[i]]));
# 		colnames(values(t.results[[i]]))[length(t1)] <- "score"
# 		#t.results[[i]] <- supplementChrom(t.results[[i]]);
# 	}

# 	t.results <- unlist(GRangesList(t.results[!sapply(t.results, is.null)]));
# 	t.results <- t.results[order(t.results$xiaoyunName)];

# 	mcols(t.results) <- mcols(t.results)[,-1*match("xiaoyunName", colnames(mcols(t.results)))];
# 	t1 <- colnames(mcols(t.results));
# 	t1[length(t1)] <- "score";
# 	colnames(mcols(t.results)) <- t1;
# 	t.results <- as.data.frame(t.results)
# 	return(t.results);
# }
