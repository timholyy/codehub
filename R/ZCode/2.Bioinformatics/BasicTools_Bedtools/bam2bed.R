#' @TODO 转换bam为bed文件，并压缩
#' @param bamfiles 输入bam文件路径。只有bamfiles=NULL时，inputDir才有效
#' @param inputDir 输入包含bam文件的目录，将自动迭代搜索，找出该目录下所有以bam结尾的文件
#' @param outDir 输出目录，输出*.bed
#' @param threads 并行线程数
#' @param gzip 是否将输出的bed进行压缩，返回*.bed.gz
#' @returnType list
#' @return 运行结果，0为成功运行
#'
#' @author ZGX
bam2bed <- function(bamfiles=NULL, inputDir=NULL, outDir=NULL, threads=24, gzip=TRUE){
	old_wd <- getwd()
	on.exit(setwd(old_wd), add = TRUE)
	checkDir(outDir)
	# 获取bam文件路径
	if(is.null(bamfiles)){
		bamfiles <- list.files(inputDir, full.names=TRUE, recursive=TRUE, pattern="bam$")
	}
	# 获取输出bed文件路径
	outBed <- paste(outDir, gsub("bam$", "bed", basename(bamfiles)), sep="/")
	outBed <- gsub("//", "/", outBed)
	# 建立bam转换bed文件的命令
	bam2bed_cmd <- paste("bamToBed -i", bamfiles, ">", outBed)
	# 并行计算
	if(!is.null(threads)){
		library(parallel)
		cl <- makeCluster(threads)
		# 转换bam为bed文件
		print("Running bamToBed ...")
		bam2bed_res <- parLapply(cl, bam2bed_cmd, function(x){return(system(x))})
		# 压缩bed文件为 *.gz
		if(gzip){
			print(paste("Compressing in", unique(dirname(outBed)), "..."))
			outBedDir <- unique(dirname(outBed))
			setwd(outBedDir)
			gzipCmd <- paste("gzip", basename(outBed))
			# 并行计算 -- 压缩bed文件为 *.gz
			print("Compressing ...")
			# 将数据导入并行节点
			clusterExport(cl=cl, list("outBedDir"), envir=environment())
			gzipRes <- parLapply(cl, gzipCmd, function(x, workDir=outBedDir){
				setwd(workDir)
				return(system(x))
			})
			# 退出并行节点
			stopCluster(cl)
			return(list(bam2bed_res=bam2bed_res, gzipRes=gzipRes))
		}else{
			# 退出并行节点
			stopCluster(cl)
			return(list(bam2bed_res=bam2bed_res))
		}
	}
}
