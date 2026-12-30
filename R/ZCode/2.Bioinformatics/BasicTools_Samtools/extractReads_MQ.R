#' @TODO 对BAM文件中的reads进行质量控制
#' @param bamfiles 输入bam文件路径。只有bamfiles=NULL时，inputDir才有效
#' @param inputDir 输入包含bam文件的目录，将自动迭代搜索，找出该目录下所有以bam结尾的文件
#' @param outDir 输出目录
#' 输出文件会以.above.mapQ.quality.bam结尾，例如quality=30，则输出文件名为 *.above.mapQ.30.bam
#' @param quality Mapping quality score阈值，默认30
#' @param threads 并行线程数
#' @returnType list
#' @return 包括运行命令和运行状态(runStat非0，则表示运行出错)
#'
#' @author ZGX
#
# testBAM <- "/IData/SingleCell/scDNAseq/Casasent_Cell_2018/bam/bam/SRR6230370.bam"
# testOutDir <- "/IData/SingleCell/scDNAseq/Casasent_Cell_2018/bam/bam.mapQ30"
# extractReads_MQ(bamfiles=testBAM, inputDir=NULL, outDir=testOutDir, quality=30, threads=24)

extractReads_MQ <- function(bamfiles=NULL, inputDir=NULL, outDir=NULL, quality=30, threads=24){
	# https://www.biostars.org/p/211541/
	# But, how to select a read below certain mapping quality - all aligned reads below mapQ 30?
	# Use SAMtools with the -U flag to output reads that don't match your filter, e.g.
	# samtools view -h -b -q 30 -U below_q30.bam aligned.bam
	# inputDir <- "/IJob/J36/Data/SRP002535/bam"
	# outDir <- "/IJob/J36/Data/SRP002535/bam.above.mapQ30"
	checkDir(outDir)
	if(is.null(bamfiles)){
		bamfiles <- list.files(inputDir, full.names=TRUE, recursive=TRUE, pattern="bam$")
	}

	suffix <- paste0(paste0(".above.mapQ", quality), ".bam")
	outfiles <- gsub("\\.bam$", suffix, basename(bamfiles))
	outfiles <- paste(outDir, outfiles, sep="/")
	runCmd <- paste("samtools view -h -@", threads, "-b -q", quality)
	runCmd <- paste(runCmd, bamfiles, "-o", outfiles)
	runRes <- list()
	for(i in 1:length(runCmd)){
		print(paste("Running", i, basename(bamfiles)[i], "..."))
		runStat <- system(runCmd[i])
		runRes[[i]] <- list(runCmd=runCmd[i], runStat=runStat)
	}
	return(runRes)
}
