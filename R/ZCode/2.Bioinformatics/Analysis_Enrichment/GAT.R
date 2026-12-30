#' @TODO 区间富集(GAT，需要部分Xteam程序，需要重写)
#
# Author: xiaoyun
###############################################################################
#参考文献：GAT: a simulation framework for testing the association of genomic intervals，bioinformatics，2013
#http://www.cgat.org/~andreas/documentation/gat/contents.html
#https://pypi.python.org/pypi/gat 目前安装的1.2.2
#安装，python2.4以上
#http://www.cgat.org/~andreas/documentation/gat/
#所有需要安装的包均从https://pypi.python.org/pypi?%3Aaction=search&term=numpy&submit=search查询
#1. 安装cython： sudo easy_install cython
#2. 安装setuptools：sudo easy_install https://pypi.python.org/packages/source/s/setuptools/setuptools-15.1.tar.gz
#3. 安装numpy：sudo easy_install https://pypi.python.org/packages/source/n/numpy/numpy-1.9.2.tar.gz
#4. 见论坛 安装blas/lapack
#5. 安装gat：sudo easy_install https://pypi.python.org/packages/source/g/gat/gat-1.2.2.tar.gz
#6. /usr/bin/gat-run.py
# source('/IJob/J24/IP.GIT/BioR/IO/IO.R')
# source('/IJob/J24/IP.GIT/BioR/BioSoftware/BioSoftware.R');
# source("/IJob/J24/IP.GIT/BioInformatics/SequencingBasis/Ranges/BasicOperation/basicOper.R");
# source('/IJob/J24/IP.GIT/BioR/BasicOperation/System/System.R')
# source('/IJob/J24/IP.GIT/BioR/HighPerformance/parrel.R')
# source('/IJob/J24/IP.GIT/BioInformatics/SequencingBasis/Ranges/BasicOperation/filterChrom.R')
#' 采用GAT完成区间集合overlap显著性的计算（该方法显著性的计算依赖于随机扰动的方法）
#' 参考文献：GAT: a simulation framework for testing the association of genomic intervals，bioinformatics，2013
#'
#' @param queryGR 查询区域集合，切记这不能有名字
#' @param refGR 参考区域集合，切记这不能有名字
#' @param genomeWorkSpaceGR 由于该方法是通过随机的方法，从特定基因组空间中取出与查询区域类似的随机区域。该参数规定了随机的时候可以从那些区域进行随机区域的产生。默认为NULL，表示使用
#' 所有基因组。如果correctMappability为TRUE，表示对区域的可映射性进行校正，即过滤掉低复杂的区域（利用的是UCSC的mappablity track中的uniqueness）
#' @correctMappability 是否将genomeWorkSpaceGR背景基因组进行mappability的校正（即把那些复杂度低的区域去除）
#' @correctGC 考虑到GC含量与许多基因组特征有关，因此，在产生随机区域时完成GC含量的校正（即产生类似GC含量分布的区域），但是特别注意：该参数一旦设定就会变得很慢
#' @param numPermutation 随机次数，最少1000，可以到10000
#' @returnType
#' @return
#' "observed": 观测到的重叠碱基数
#' "expected": 期望的重叠碱基数
#' "CI95low": 期望的95%置信--低
#' "CI95high": 期望的95%置信--高
#' "stddev": 期望的标准差
#' "fold": fold enrichment
#' "l2fold": log2的fold enrichment
#' "pvalue": P值
#' "qvalue": 没用 就一次检验，如果有多次，可以自行完成多重校正
#' "track_nsegments": 查询区间的数目
#' "track_size": 查询区间的碱基数目
#' "track_density": 查询区间的碱基数目占背景基因组的比例
#' "annotation_nsegments": 参考区间的数目
#' "annotation_size": 参考区间的碱基数目
#' "annotation_density": 参考区间的碱基数目占背景基因组的比例
#' "overlap_nsegments": 查询与参考重叠的区间数目
#' "overlap_size": 查询与参考重叠的碱基数目
#' "overlap_density": 查询与参考重叠的碱基数目与背景基因组的比例
#' "percent_overlap_nsegments_track": 查询区域中有百分多少与参考区域有重叠（以区域为计数）
#' "percent_overlap_size_track": 查询区域中有百分多少与参考区域有重叠（以base为计数）
#' "percent_overlap_nsegments_annotation": 参考区域中有百分多少与查询区域有重叠（以区域为计数）
#' "percent_overlap_size_annotation": 参考区域中有百分多少与查询区域有重叠（以base为计数）

#' @author xiaoyun
#' @export
GAT <- function(queryGR, refGR, backgroundGR=NULL, genome="hg19", correctMappability=FALSE, correctGC=FALSE, numPermutation=1000, GAT.cmdName="GAT", threads=0){
  # source('/IJob/J24/IP.GIT/BioR/IO/IO.R')
  # source('/IJob/J24/IP.GIT/BioR/BioSoftware/BioSoftware.R');
  # source("/IJob/J24/IP.GIT/BioInformatics/SequencingBasis/Ranges/BasicOperation/basicOper.R");
  # source('/IJob/J24/IP.GIT/BioR/BasicOperation/System/System.R')
  # source('/IJob/J24/IP.GIT/BioR/HighPerformance/parrel.R')
  # source('/IJob/J24/IP.GIT/BioInformatics/SequencingBasis/Ranges/BasicOperation/filterChrom.R')
  library(GenomicRanges)
  queryGR <- convertDataFrame2GR(queryGR);
  refGR <- convertDataFrame2GR(refGR);
	#建立临时文件夹
	t.tempdir <- tempdir.xiao(TRUE)

	GAT.cmd <- BioSoftware(GAT.cmdName)

	#输出bed文件
	library(rtracklayer)
	t.bed.query <- file.path(t.tempdir, "queryGR.bed")
	t.bed.ref <- file.path(t.tempdir, "refGR.bed")
	t.bed.background <- file.path(t.tempdir, "backgroundGR.bed")
	t.log <- file.path(t.tempdir, "GAT.log")

	#过滤掉例如chrM上的区间
	queryGR <- filterChrom(queryGR, genome=genome)
	refGR <- filterChrom(refGR, genome=genome)
	#均不能有名字
	names(queryGR) <- NULL;
	names(refGR) <- NULL;


	export(queryGR, t.bed.query, format="bed")
	export(refGR, t.bed.ref, format="bed")

	if(genome == "hg19"){
		if(correctMappability){
			t.bed.background <- "/pub5/xiaoyun/BioData/Genomics/Mappablity/hg19/Mappability.uniqueness.35.hg19.bed"
			cat(as.character(Sys.time()), ": 进行Mappability校正，文件为", t.bed.background, "\n");
		}else{
			if(is.null(backgroundGR)){
				library(GenomicRanges)
				backgroundGR <- GRanges(seqnames=as.character(chromInfo.hg19[,1]), ranges=IRanges(start=1, end=chromInfo.hg19[,2]), strand="*")
				export(backgroundGR, t.bed.background, format="bed")
			}
		}
	}



	#--ignore-segment-tracks tells gat to ignore the fourth column in the tracks file and assume that all intervals in this file belong to the same track. If not given, each interval would be treated separately.
	#校正GC含量（即Isochores）
	if(correctGC){
		cat(as.character(Sys.time()), ": 进行GC含量校正", "\n");
		t.cmd <- paste(GAT.cmd, " --num-threads=", threads, " --segments=", t.bed.query, " --annotations=", t.bed.ref, " --workspace=", t.bed.background, " --isochore-file=", "/pub5/xiaoyun/BioData/Genomics/Isochores/iso_hg19.bed", " --ignore-segment-tracks", " --num-samples=", numPermutation, " --log=", t.log, sep="")
	}else{
		t.cmd <- paste(GAT.cmd, " --num-threads=", threads, " --segments=", t.bed.query, " --annotations=", t.bed.ref, " --workspace=", t.bed.background, " --ignore-segment-tracks", " --num-samples=", numPermutation, " --log=", t.log, sep="")
	}
	print(t.cmd)
	temp <- SystemX(t.cmd);
	unlink(t.tempdir, recursive=TRUE)
	temp <- sapply(temp, function(x) strsplit(x, "\t"))
	t.result <- temp[[2]]
	names(t.result) <- temp[[1]]
	t.result <- t.result[-(1:2)]
	t.result2 <- as.numeric(t.result)
	names(t.result2) <- names(t.result);

	return(t.result2)
}





filterChrom <- function(reference, genome="hg19", keepChrs=NULL, filterChrs=NULL, keepX=TRUE, keepY=TRUE, unique=FALSE, sort=FALSE, filterOutRegion=FALSE, del5length=0, del3length=0){
  if(genome=="hg18"){
    chromInfo <- chromInfo.hg18;
    t.chr <- paste("chr", c(1:22, "X", "Y"), sep="");
  }
  if(genome=="hg19"){
    chromInfo <- chromInfo.hg19;
    t.chr <- paste("chr", c(1:22, "X", "Y"), sep="");
  }
  if(genome=="mm10"){
    chromInfo <- chromInfo.mm10;
    t.chr <- paste("chr", c(1:19, "X", "Y"), sep="");
  }
  if(genome=="mm9"){
    chromInfo <- chromInfo.mm9;
    t.chr <- paste("chr", c(1:19, "X", "Y"), sep="");
  }
  #需要保留的染色体

  if(!keepX){
    t.chr <- t.chr[!(t.chr %in% "chrX")];
  }
  if(!keepY){
    t.chr <- t.chr[!(t.chr %in% "chrY")];
  }
  if(!is.null(filterChrs)){
    t.chr <- t.chr[!(t.chr %in% filterChrs)];
  }
  if(!is.null(keepChrs)){
    #保留的染色体必须是标准染色体，否则不保留
    t.chr <- intersect(keepChrs, t.chr);
  }
  #reference <- reference[seqnames(reference) %in% t.chr];
  #redefine the chromosome names
  #这种方式有一个巨大的限制就时GRangeList里面如果由一个元素中多个region都满足条件，但有一个不满足，该元素将被直接删除
  if(class(reference) == "GRangesList"){
    temp1 <- unlist(reference);
    temp1$xiao.name <- rep(names(reference), elementNROWS(reference))
    seqlevels(temp1) <- t.chr[t.chr %in% seqlevels(temp1)]
    temp2 <- temp1;
    temp2$xiao.name <- NULL
    reference <- split(temp2, temp1$xiao.name);
  }else{
    seqlevels(reference) <- t.chr[t.chr %in% seqlevels(reference)]
  }

  #the boundary filter for regions
  lengthFilter <- function(ref, chromInfo, del5length, del3length){
    t1 <- split(ref, seqnames(ref));
    t2 <- lapply(t1, function(x){
      #the length of a specific length of chromosome
      t.len <- chromInfo[match(unique(seqnames(x)), chromInfo[,"chrom"]),"length"];
      return(((start(x) >= del5length) & (end(x) <= (t.len-del3length))));
    });
    ref <- ref[unlist(t2)];
  }
  if(filterOutRegion){
    if(class(reference) != "GRangesList"){
      reference <- sort(reference);
      reference <- lengthFilter(ref=reference, chromInfo=chromInfo, del5length=del5length, del3length=del3length);
    }else{
      reference <- endoapply(reference, function(x){
        lengthFilter(ref=x, chromInfo=chromInfo, del5length=del5length, del3length=del3length)
      })
    }
  }
  if(unique){
    reference <- unique(reference);
  }
  seqlengths(reference) <- chromInfo[match(seqlevels(reference), chromInfo[,"chrom"]),"length"];
  if(sort){
    reference <- sort(reference)
  }
  return(reference);
}
