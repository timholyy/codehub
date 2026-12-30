#' @TODO hisat2比对fastq文件到bam
#' @param file_1 输入的fastq文件路径
#' @param file_2 输入的fastq文件路径
# 如果file_2不为NULL，hisat2将进行paired-end reads比对，file_1和file_2分别对应 hisat2 参数 -1, -2
# 如果file_2为NULL，hisat2将进行single-end reads比对，file_1对应 hisat2 参数 -U
# 注意，如果file_1为长度大于1的路径向量，将会将这些fastq文件合并比对（多个run/lanes的情况），并输出一个sam文件
#' @param out_prefix 输出文件前缀，对应 hisat2 参数 -S
# 若 out_prefix=/pub5/xxx，则输出的sam文件为 /pub5/xxx.sam
#' @param assembly 比对的参考基因组，可选c("grch38", "grcm38")，对应 hisat2 参数 -x，对应 hisat2/indexes 目录
#' @param isBAM， 是否将返回的 sam 转换为 bam
#' @param threads 指定线程数
#' @param add_chr Add ‘chr’ to reference names in alignment (e.g., 18 to chr18)
#' @param rm_chr Remove ‘chr’ from reference names in alignment (e.g., chr18 to 18)
#
# 注意，针对add_chr和rm_chr两个参数进行解释。
# 这两个参数需要根据hisat2/indexes来设置，特别是需要结合stringtie等后续分析工具的时候
# 这里以stringtie为例进行说明，在运行stringtie进行表达谱定量的时候，出现了如下这样的错误：
# WARNING: no reference transcripts were found for the genomic sequences where reads were mapped! 
# Please make sure the -G annotation file uses the same naming convention for the genome sequences.
# 这是因为：
# 在用hisat2比对时，使用的是grch38参考基因组，其中的染色体编号是纯数字，例如，1, 2, 3, ...
# 而在stringtie定量时，使用的是Gencode的注释gtf文件，其中的染色体编号具有chr前缀，例如，chr1, chr2 ,chr3, ...
# 因此出现了不一致的情况
#
# 简单来说，使用UCSC hg38 genome会更方便，因为其染色体编号与Gencode一致。
# 除此之外也可以下载hisat2提供的genome_tran文件，该压缩文件包含了indexes和基因注释gtf文件
# http://daehwankimlab.github.io/hisat2/download/
#
# 解决方案：
# 1. 设定add_chr和rm_chr参数，使用hisat2重跑数据
# 2. 修改基因注释gtf文件中全部的染色体名（不推荐）
#
#' @param hisat2_home 指定hisat2_home目录
#' @returnType 
#' @return 
#' @author ZGX
# 
# http://daehwankimlab.github.io/hisat2/manual/

hisat2_core <- function(file_1=NULL, file_2=NULL, out_prefix=NULL, assembly="grch38", threads=18, 
	add_chr=FALSE, rm_chr=FALSE, isBAM=TRUE, not_run=FALSE,
	hisat2_home="/lustre/liuh/Software/hisat2/", samtools_path="/lustre/inspur/bin/samtools"){
	# 确保输出目录存在
	checkDir(dirname(out_prefix))
	# 设定hisat2固有路径
	hisat2_path <- paste0(hisat2_home, "hisat2-2.2.1/hisat2")
	ref_genome_prefix <- paste0(hisat2_home, assembly, "/genome")
	# /lustre/liuh/Software/hisat2/grcm38/genome
	# 设定参考基因组目录
	run_cmd <- paste(hisat2_path, "--dta -t", ref_genome_prefix)
	# 另外一定要加上 --dta，后续用Stringtie处理会更容易一些，这是StringTie使用说明里面的一句话：【NOTE: be sure to run HISAT2 with the --dta
	# 拼接输入文件
	if(is.null(file_2)){
		# To combine multiple lanes, you would provide all the read1 files as a comma separated 
		# list for the ‘-1’ input argument, and then all read2 files as a comma separated list 
		# for the ‘-2’ input argument, (where both lists have the same order) 
		# 单末端(unpaired reads)
		if(length(file_1)>1){
			file_1 <- paste(file_1, collapse=",")
			run_cmd <- paste(run_cmd, "-U", file_1)
		}else{
			run_cmd <- paste(run_cmd, "-U", file_1)
		}
		
	}else{
		# 双末端
		if(length(file_1)>1){
			file_1 <- paste(sort(file_1), collapse=",")
			file_2 <- paste(sort(file_2), collapse=",")
			run_cmd <- paste(run_cmd, "-1", file_1, "-2", file_2)
		}else{
			run_cmd <- paste(run_cmd, "-1", file_1, "-2", file_2)
		}
		
	}
	# The upstream/downstream mate orientations for a valid paired-end alignment against
	# the forward reference strand. E.g., if 
	# --fr is specified and there is a candidate paired-end alignment where mate 1 appears upstream of 
	# the reverse complement of mate 2 and the fragment length constraints (-I and -X) are met, that 
	# alignment is valid. Also, if mate 2 appears upstream of the reverse complement of mate 1 and all 
	# other constraints are met, that too is valid. 
	# --rf likewise requires that an upstream mate1 be reverse-complemented and a downstream mate2 be 
	# forward-oriented. 
	# --ff requires both an upstream mate 1 and a downstream mate 2 to be forward-oriented. 
	# Default: --fr (appropriate for Illumina’s Paired-end Sequencing Assay).
	# http://daehwankimlab.github.io/hisat2/manual/
	# 输出文件 -- sam
	out_sam <- paste0(out_prefix, ".sam")
	run_cmd <- paste(run_cmd, "-S", out_sam)
	# 设置线程
	run_cmd <- paste(run_cmd, "-p", threads)
	# 是否操作染色体名字
	if(add_chr){
		run_cmd <- paste(run_cmd, "--add-chrname")
	}
	if(rm_chr){
		run_cmd <- paste(run_cmd, "--remove-chrname")
	}
	
	if(not_run){
		cmd_res_part <- sam2bam(sam_file=out_sam, rm_bam_file=TRUE, samtools_path=samtools_path, not_run=not_run)
		cmd_res <- c(run_cmd, cmd_res_part)
		return(cmd_res)
	}else{
		# 打印并执行hisat2命令
		print(run_cmd)
		system(command=run_cmd)
		# 将hisat2返回的sam文件转换为bam文件并建立索引
		if(isBAM){
			sam2bam(sam_file=out_sam, rm_bam_file=TRUE, samtools_path=samtools_path, not_run=not_run)
		}
	}
}
