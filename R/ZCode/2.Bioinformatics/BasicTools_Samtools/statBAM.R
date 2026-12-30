#' @TODO 统计BAM文件中的total_reads, mapped_reads, unmapped_reads
#' @param bamfiles 输入bam文件路径
#' @param outFileTmp 临时文件输出路径
#' @param sorted 输入的bam文件是否已经用samtools排序了（是否有匹配的bam.bai）
#' @returnType data.frame
#' @return 
#'
# > head(totalReadArr)
#                total_reads mapped_reads unmapped_reads
# GSM2449980.bam   140092496     50689105       89403391
# GSM2449981.bam    44537870     10098663       34439207
# GSM2449979.bam    47612702     42182626        5430076
# GSM1693798.bam    50669413     49062291        1607122
# GSM1693799.bam    41231813     39195086        2036727
# GSM1693800.bam    54614311     53918907         695404
#' @author ZGX

getTotalReads <- function(bamfiles=NULL, outFileTmp=NULL, sorted=TRUE){
	# inputfiles <- c("/pub5/xiaoyun/BigData/Temp/ChIRP/MDA-MB-231/HOTAIR/GSE31332_GSM820433_GSM820435/2.BOWTIE/GSM820433.bam",
	# "/pub5/xiaoyun/BigData/Temp/ChIRP/MDA-MB-231/HOTAIR/GSE31332_GSM820434_GSM820435/2.BOWTIE/GSM820434.bam")
	resList <- list()
	for(i in 1:length(bamfiles)){
		inputfileTmp <- bamfiles[i]
		print(paste("Running statistic of sequencing reads for", basename(inputfileTmp)))
		# 统计bam信息
		# bam文件是否排序
		if(sorted){
			system(paste("samtools idxstats", inputfileTmp, ">", outFileTmp))
			# The output is TAB-delimited with each line consisting of reference
			# sequence name, sequence length, # mapped reads and # unmapped reads.
			# It is written to stdout.
			#system(paste("samtools flagstat", inputfile, ">", outFile))
		}else{
			system(paste("samtools view -c -F 4", inputfileTmp, ">", outFileTmp))
		}
		# outFile <- "/pub5/xiaoyun/BigData/Temp/ChIRP/MDA-MB-231/HOTAIR/GSE31332_GSM820433_GSM820435/2.BOWTIE/test2"
		stat_bam <- read.table(outFileTmp, sep="\t", header=FALSE)
		colnames(stat_bam) <- c("chr", "length", "mapped_reads", "unmapped_reads")
		# 提取统计信息
		mapped_reads <- sum(stat_bam[,"mapped_reads"])
		unmapped_reads <- sum(stat_bam[,"unmapped_reads"])
		total_reads <- mapped_reads+unmapped_reads
		# 组合返回list
		resList[[i]] <- c(total_reads=total_reads, mapped_reads=mapped_reads, unmapped_reads=unmapped_reads)
	}
	# 转换为矩阵
	resArr <- as.data.frame(resList)
	# 以file name命名
	colnames(resArr) <- basename(bamfiles)
	resArr <- t(resArr)
	return(resArr)
}

# total_reads   mapped_reads unmapped_reads
# 	 13545775       10872807        2672968
#
# [[2]]
# total_reads   mapped_reads unmapped_reads
# 	 12011503       10303240        1708263
