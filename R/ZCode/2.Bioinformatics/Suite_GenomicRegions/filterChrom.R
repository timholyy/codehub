#' @TODO 检查区间是否超出染色体范围（该函数被重复定义多次，需要重写以及去除冗余定义）
#' @param input_regions 输入区间集合
# 必须有列名，且必须为c("chr", "start", "end") 是否有strand .etc 随意
#' @param genome 基因组版本
#' @returnType 向量
#' @return 超出基因组范围的区间的索引
#'
#' @author ZGX
checkOutChrRange <- function(input_regions=NULL, genome="hg19"){
    chrLength <- c(249250621, 243199373, 198022430, 191154276, 180915260, 171115067, 159138663, 146364022, 141213431, 135534747, 135006516, 133851895, 115169878, 107349540, 102531392, 90354753, 81195210, 78077248, 59128983, 63025520, 48129895, 51304566, 155270560, 59373566)
    chrSizeArr <- data.frame(chr=paste("chr", c(1:22,"X","Y"), sep=""), length=chrLength)

    outStartIdx <- which(input_regions$start<0)
    checkEndArr <- input_regions[,c("chr","end")]
    checkEndArr.merged <- merge(checkEndArr, chrSizeArr, by="chr")
    outEndIdx <- which(checkEndArr.merged$end>checkEndArr.merged$length)
    if(length(outStartIdx)>0 || length(outEndIdx)>0)
        print("Warning! out of chromosome range!")
    outIdx <- union(outStartIdx, outEndIdx)
    return(outIdx)
}
# # OK: Add comment
# #
# # Author: wintarcy
# ###############################################################################
# # Date:  Wed May 30 16:31:41 2018 ------------------------------
# # Author: aimin ; Descrp: 版本更新后seqlevels()函数中的force参数被移除，这里需要将该参数直接删除
# source('/IJob/J24/IP.GIT/BioR/BioData/BioData.R');
# #提取染色体基础坐标信息
# load(BioData("chromInfo"));
# #' adjust the chromosome region information,
# #' @param reference : now it can support GRanges and GRangesList（如果时GRangeList，name不能为空）
# #' @param genome
# #' @param keepChrs : only keeep the specified chromosomes
# #' @param filterChrs : remove the specified chromosomes
# #' @param keepX : whether keep X chromosome
# #' @param keepY : whether keep Y chromosome
# #' @param unique: whether return unique regions
# #' @param filterOutRegion : examine whether some regions exceed the largest length of chromosomes, remove them
# #' @param del5length, the start postions must greater than the length for each chromsome
# #' @param del3length, the end postions must less than the (length of chromosome - del3length)
# #' @returnType
# #' @return
# #'
# #' @author xiaoyun
# #' @export
# filterChrom <- function(reference, genome="hg19",
# 		keepChrs=NULL, filterChrs=NULL, keepX=TRUE, keepY=TRUE,
# 		unique=FALSE, sort=FALSE,
# 		filterOutRegion=FALSE, del5length=0, del3length=0){
#
# 	if(genome=="hg18"){
# 		chromInfo <- chromInfo.hg18;
# 		t.chr <- paste("chr", c(1:22, "X", "Y"), sep="");
# 	}
# 	if(genome=="hg19"){
# 		chromInfo <- chromInfo.hg19;
# 		t.chr <- paste("chr", c(1:22, "X", "Y"), sep="");
# 	}
# 	if(genome=="mm10"){
# 		chromInfo <- chromInfo.mm10;
# 		t.chr <- paste("chr", c(1:19, "X", "Y"), sep="");
# 	}
# 	if(genome=="mm9"){
# 		chromInfo <- chromInfo.mm9;
# 		t.chr <- paste("chr", c(1:19, "X", "Y"), sep="");
# 	}
# 	#需要保留的染色体
#
# 	if(!keepX){
# 		t.chr <- t.chr[!(t.chr %in% "chrX")];
# 	}
# 	if(!keepY){
# 		t.chr <- t.chr[!(t.chr %in% "chrY")];
# 	}
# 	if(!is.null(filterChrs)){
# 		t.chr <- t.chr[!(t.chr %in% filterChrs)];
# 	}
# 	if(!is.null(keepChrs)){
# 		#保留的染色体必须是标准染色体，否则不保留
# 		t.chr <- intersect(keepChrs, t.chr);
# 	}
#
#
# 	#reference <- reference[seqnames(reference) %in% t.chr];
#
#
# 	# redefine the chromosome names
# 	# 这种方式有一个巨大的限制就时GRangeList里面如果由一个元素中多个region都满足条件，但有一个不满足，该元素将被直接删除
# 	# print(class(reference))
# 	if(class(reference) == "GRangesList"){
# 		temp1 <- unlist(reference);
# 		temp1$xiao.name <- rep(names(reference), elementNROWS(reference))
# 		seqlevels(temp1) <- t.chr[t.chr %in% seqlevels(temp1)]
# 		temp2 <- temp1;
# 		temp2$xiao.name <- NULL
# 		reference <- split(temp2, temp1$xiao.name);
#
# 	}else{
# 		# Date:  Wed Jun 27 16:20:39 2018 ------------------------------
# 	 	# Author: ZGX
# 		# Descrp: 还是有问题
# 		# 在谢爱民修改版本之前是 seqlevels(reference, force=TRUE) <- t.chr[t.chr %in% seqlevels(reference)]，当时报错：unused argument force
# 		# 但目前还是遇到问题，因为有一些read应该被去除掉
# 		# 阅读帮助文档后，认为应该采用pruning.mode="coarse"，因为该参数在遇到需要“修剪”的reads时将会删除该reads，而不是对其进行修改，适用于paired-end reads
# 		# 帮助描述如下：
# 		# pruning.mode: When some of the seqlevels to drop from 'x' are in use (i.e. have ranges on them), the ranges on these sequences need to be removed before the seqlevels can be dropped.
# 		# The 'pruning.mode' argument controls how to _prune_ 'x'.
# 		# Four pruning modes are currently defined: '"error"'(default, no pruning is done and an error is raised), '"coarse"', '"fine"', and '"tidy"'.
# 		# "coarse": Remove the elements in 'x' where the seqlevels to drop are in use. Typically reduces the length of 'x'.
# 		# Note that if 'x' is a list-like object (e.g.  GRangesList, GAlignmentPairs, or GAlignmentsList), then any list element in 'x' where at least one of the sequence levels to drop is in use is _fully_ removed.
# 		# In other words, when 'pruning.mode="coarse"', the 'seqlevels' setter will keep or remove _full list elements_ and not try to change their content.
# 		# This guarantees that the exact ranges (and their order) inside the individual list elements are preserved.
# 		# This can be a desirable property when the list elements represent compound features like exons grouped by transcript (stored in a GRangesList object as returned by 'exonsBy(
# 		# , by="tx")'), or paired-end or fusion reads, etc...
# 		#
# 		###################################################################
# 		seqlevels(reference,  pruning.mode="coarse") <- t.chr[t.chr %in% seqlevels(reference)]
# 		# 如果不添加该参数，则会报如下错误
# 		# Error in GenomeInfoDb:::getDanglingSeqlevels(x, new2old = new2old, pruning.mode = pruning.mode,  :
# 	  # The following seqlevels are to be dropped but are currently in use
# 	  # (i.e. have ranges on them): chrY. Please use the 'pruning.mode'
# 	  # argument to control how to prune 'x', that is, how to remove the ranges
# 	  # in 'x' that are on these sequences. For example, do something like:
# 		#
# 	  # seqlevels(x, pruning.mode="coarse") <- new_seqlevels
# 		#
# 	  # or
# 		#
# 	  # keepSeqlevels(x, new_seqlevels, pruning.mode="coarse")
# 		#
# 	  # See ?seqinfo for a description of the pruning modes.
# 	}
#
# 	#the boundary filter for regions
# 	lengthFilter <- function(ref, chromInfo, del5length, del3length){
# 		t1 <- split(ref, seqnames(ref));
# 		t2 <- lapply(t1, function(x){
# 					#the length of a specific length of chromosome
# 					t.len <- chromInfo[match(unique(seqnames(x)), chromInfo[,"chrom"]),"length"];
# 					return(((start(x) >= del5length) & (end(x) <= (t.len-del3length))));
# 				});
# 		ref <- ref[unlist(t2)];
# 	}
#
#
# 	if(filterOutRegion){
# 		if(class(reference) != "GRangesList"){
# 			reference <- sort(reference);
# 			reference <- lengthFilter(ref=reference, chromInfo=chromInfo, del5length=del5length, del3length=del3length);
# 		}else{
# 			reference <- endoapply(reference, function(x){
# 						lengthFilter(ref=x, chromInfo=chromInfo, del5length=del5length, del3length=del3length)
# 					})
# 		}
# 	}
#
# 	if(unique){
# 		reference <- unique(reference);
# 	}
# 	seqlengths(reference) <- chromInfo[match(seqlevels(reference), chromInfo[,"chrom"]),"length"];
#
# 	if(sort){
#       reference <- sort(reference)
#   }
# 	return(reference);
# }
