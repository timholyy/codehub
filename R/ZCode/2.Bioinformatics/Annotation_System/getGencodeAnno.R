#' @TODO 基于 GENCODE gtf注释文件，提取基因的注释信息
#' @param  gencodeAnno.gtf.gz 下载的GENCODE注释文件，gz文件即可，无需解压
#' @param  extract 从该文件中提取什么信息，默认为gene，可选如下
	# > unique(resAnno[,3])
	# [1] gene           transcript     exon           CDS            start_codon
	# [6] stop_codon     UTR            Selenocysteine
#' @returnType data.frame
#' @return 基因注释信息
#'
#' @author ZGX
getGencodeAnno <- function(gencodeAnno.gtf.gz=NULL, extract="gene"){
	# gencodeAnno.gtf.gz <- "/IJob/J36/Data/gencode.v27lift37.annotation.gtf.gz"
	# 读取GENCODE注释
	gencodeAnno <- read.table(gencodeAnno.gtf.gz, sep="\t")
	if(!is.null(extract)){
		# > unique(resAnno[,3])
		# [1] gene           transcript     exon           CDS            start_codon
		# [6] stop_codon     UTR            Selenocysteine
		# gencodeAnno <- gencodeAnno.v27
		exIdx <- which(as.character(gencodeAnno[,3])==extract[1])
		gencodeAnno <- gencodeAnno[exIdx,]
	}
	# 提取注释列，以获取基因的name和id
	annoStr <- as.character(gencodeAnno[,9])
	# 去除不相关信息
	annoStr2 <- gsub("; level.*", "", annoStr)
	# [1] "gene_id ENSG00000223972.5_2; gene_type transcribed_unprocessed_pseudogene; gene_name DDX11L1"
	# [2] "gene_id ENSG00000223972.5_2; transcript_id ENST00000456328.2_1; gene_type transcribed_unprocessed_pseudogene; gene_name DDX11L1; transcript_type processed_transcript; transcript_name DDX11L1-202"
	# [3] "gene_id ENSG00000223972.5_2; transcript_id ENST00000456328.2_1; gene_type transcribed_unprocessed_pseudogene; gene_name DDX11L1; transcript_type processed_transcript; transcript_name DDX11L1-202; exon_number 1; exon_id ENSE00002234944.1_1"
	annoStr2 <- gsub("; transcript_type.*", "", annoStr2)
	# [1] "gene_id ENSG00000223972.5_2; gene_type transcribed_unprocessed_pseudogene; gene_name DDX11L1"
	# [2] "gene_id ENSG00000223972.5_2; transcript_id ENST00000456328.2_1; gene_type transcribed_unprocessed_pseudogene; gene_name DDX11L1"
	# [3] "gene_id ENSG00000223972.5_2; transcript_id ENST00000456328.2_1; gene_type transcribed_unprocessed_pseudogene; gene_n
	annoStr2 <- gsub("; transcript_id .*; gene_type ", "; gene_type ", annoStr2)
 	# [1] "gene_id ENSG00000223972.5_2; gene_type transcribed_unprocessed_pseudogene; gene_name DDX11L1"
	# [2] "gene_id ENSG00000223972.5_2; gene_type transcribed_unprocessed_pseudogene; gene_name DDX11L1"
	# [3] "gene_id ENSG00000223972.5_2; gene_type transcribed_unprocessed_pseudogene; gene_name DDX11L1"
	annoStr2 <- gsub("; gene_status .*; gene_name", "; gene_name", annoStr2)
	# 分割基因id和name，并生成矩阵
	annoStr2List <- strsplit(annoStr2, split="; ")
	# listLength <- sapply(annoStr2List, length)
	# table(listLength)
	# annoStr2[head(which(listLength==4))]
	annoStr2Arr <- as.data.frame(annoStr2List)
	annoStr2Arr <- t(annoStr2Arr)
	rownames(annoStr2Arr) <- NULL
	colnames(annoStr2Arr) <- c("gene_id", "gene_type", "gene_name")
	# 去除没有用的标签
	annoStr2Arr[,1] <- gsub("\\..*", "", gsub("gene_id ", "", as.character(annoStr2Arr[,1])))
	annoStr2Arr[,2] <- gsub("gene_type ", "", as.character(annoStr2Arr[,2]))
	annoStr2Arr[,3] <- gsub("gene_name ", "", as.character(annoStr2Arr[,3]))
	# 合并注释并排序
	resAnno <- data.frame(gencodeAnno, annoStr2Arr)
	resAnno <- resAnno[,c("V1", "V2", "V3", "V4", "V5", "V6", "V7", "V8", "gene_id", "gene_name", "gene_type", "V9")]
	return(resAnno)
}

# source("https://bioconductor.org/biocLite.R")
# biocLite("rtracklayer")
# biocLite("SummarizedExperiment")
# gtf1 <- rtracklayer::import('Homo_sapiens.GRCh38.90.chr.gtf')
# gtf_df <- as.data.frame(gtf1)
# geneid_df <- dplyr::select(gtf_df,c(gene_name,gene_id,gene_biotype))

# ===========================================================================================================================================
# 之前写的另外一个函数，暂时不处理
# ===========================================================================================================================================


#
# ### annoDir 注释文件所在路径
# getGenomicFeatures <- function(annoDir=NULL, target=c("Gene", "Intron", "Exon", "Intergenic", "UTR"), tmpDir="/pub6/temp/lncRNATarPattern/"){
#   # gz.files <- list.files(fileDir, all.files = T, full.names = T, recursive = T )
#   # gz.files <- gz.files[grep(".gz", gz.files)]
#   print("Run linux command first")
#   print("Get description in this function by type function name in R")
#   # # 设置注释文件路径，这个只测试了Gencode gtf注释，别的不知道是否能用
#   # # export annotaionFile="/pub6/temp/lncRNATarPattern/revising20180310/S0.Data/gencode.v27lift37.annotation.gtf.gz"
#   # # 设置输出目录
#   # # cd /pub6/temp/lncRNATarPattern/revising20180310/S0.Data/tmp
#   # # 基于注释文件的第三列，提取Exon区间
#   # zcat $annotaionFile | awk 'BEGIN{OFS="\t";} $3=="exon" {print $1,$4,$5}' > exon.tmp.bed
#   # sortBed -i exon.tmp.bed > exon.sort.bed
#   # mergeBed -i exon.sort.bed > exon.merged.bed
#   # # 注意有一些区间的染色体名非常奇怪，形如GL000193.1
#   # # [zhangguanx2014@b4 tmp]$ wc -l exon.merged.bed
#   # # 312845 exon.merged.bed
#   # # [zhangguanx2014@b4 tmp]$ wc -l Exon.bed
#   # # 312649 Exon.bed
#   # # 共涉及196个外显子，因此直接删除了
#   # cat exon.merged.bed | grep ^chr > Exon.bed
#   # # 提取Gene区间
#   # zcat $annotaionFile | awk 'BEGIN{OFS="\t";} $3=="gene" {print $1,$4,$5}' > gene.tmp.bed
#   # sortBed -i gene.tmp.bed > gene.sort.bed
#   # cat gene.sort.bed | grep ^chr > Gene.bed
#   # # 基于Gene和Exon区间，提取Intron
#   # subtractBed -a Gene.bed -b exon.bed > Intron.bed
#   # # 提取UTR
#   # zcat $annotaionFile | awk 'BEGIN{OFS="\t";} $3=="UTR" {print $1,$4,$5}' > utr.tmp.bed
#   # sortBed -i utr.tmp.bed > utr.sort.bed
#   # cat utr.sort.bed | grep ^chr > UTR.bed
#   # # 基于染色体信息和Gene区间，提取Intergenic
#   # # fetchChromSizes hg19 > chrom_info.txt
#   # # sortBed -i /pub5/xiaoyun/BioSoftware/bedtools2/genomes/human.hg19.genome > human.hg19.genome.sort
#   # cat /pub5/xiaoyun/BioSoftware/bedtools2/genomes/human.hg19.genome | grep ^chr > human.hg19.genome
#   # # faidx是按照human.hg19.genome中的顺序进行排序
#   # sortBed -i Gene.bed -faidx human.hg19.genome > Gene.bed.sort
#   # complementBed -i Gene.bed.sort -g human.hg19.genome > Intergenic.bed
#   #
#   # annoDir <- "/pub6/temp/lncRNATarPattern/revising20180310/S0.Data/tmp/"
#   # target=c("Gene", "Intron", "Exon", "Intergenic", "UTR")
#   bedfiles <- paste0(annoDir, target, ".bed")
#
#   annoList <- readAllTables(bedfiles, colNames=c("chr", "start", "end"), sep="\t", stringsAsFactors=FALSE, header=FALSE, skip=0)
#   annoList2 <- lapply(annoList, function(x){
#     x <- data.frame(x, "*")
#     colnames(x) <- c("chr", "start", "end", "strand")
#     return(x)
#   })
#   names(annoList2) <- gsub(".bed", "", names(annoList2))
#   #  tableList <- list()
#   return(annoList2)
# }
#
# #decompressFiles("/pub5/xiaoyun/BigData/Epigenome/H3K27me3/ChIPBED"); ##解压ChIP Bed文件
# #decompressFiles("/pub5/xiaoyun/BigData/Epigenome/H3K27me3/InputBED"); ##解压Input Bed文件
