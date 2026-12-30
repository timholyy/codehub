#' @TODO 对比对后的bam文件进行向下抽样，以获得不同total reads数的bam文件
#' @param bamfiles 输入的bam文件路径
#' @param outDir 输出目录
#' @param fraction 提取多少read，用%计算，例如fraction=75是提取75%的read
#' fraction参数会影响输出文件名，以75为例，输出文件为 $outDir/GSM111111.sub75.bam
#' @returnType 向量
#' @return system执行结果，0为成功运行，其余的都是有错误
#'
#' @author ZGX

subsampleReads <- function(bamfiles=NULL, outDir=NULL, fraction=75){
	# 获取输出文件路径
	outfile <- gsub(".bam", paste0(".sub", fraction, ".bam"), basename(bamfiles))
	outfile <- paste(outDir, outfile, sep="/")
	outfile <- gsub("//", "/", outfile)
	# 确保输出目录存在
	checkDir(outDir)
	runCmd <- paste("samtools view -s", fraction/100, "-b", bamfiles, ">", outfile)
	runRes <- list()
	for(i in 1:length(runCmd)){
		print(paste("Running for", basename(bamfiles)[i], "..."))
		runRes[[i]] <- system(runCmd[i])
	}
	return(runRes)
}
