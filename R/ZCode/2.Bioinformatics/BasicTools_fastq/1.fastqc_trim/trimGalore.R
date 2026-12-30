#' @TODO 质量控制-trim galore
###################################################################################
# 函数功能简介：使用trim galore进行fastq文件质量控制

###################################################################################
# 创建作者: 龙志林
# 日期：2018/10/18
# 论坛网址： http://210.46.85.145/showtopic-2278.aspx
###################################################################################


###################################################################################
# 修改日志
###################################################################################
# 1) 日期：               修改者：
#    简要修改内容：
#
#

###################################################################################
#函数名称：trimGalore
#' @param fq.files: fastq文件路径
#' @param outDir: 结果输出目录，要求具有可写权限。注意目录结尾不需要"/"，例如"/IData/CancerOMICS/SkinCancer/Hugo_Cell_2017"
#' @param pairEND: 逻辑值，指明是单末端还是双末端
#' @param is.phred33Encoding: 逻辑值，指示碱基编码格式是否为phred33，FALSE则为phred64。一般使用fastqc软件能够判断出来，sanger/illumina 1.9为phred33，illumina 1.3/1.5为phred64。
#' @param pattern: fastq文件的末尾模式，通常为"fastq.gz"、"fastq"、"fa.gz"。
#' @param q: read质量阈值，Trim Galore软件默认要求read最小质量得分为20
#' @param length: read长度阈值，Trim Galore软件默认要求read最小长度为20。对于paired-end数据，则要求两个配对的read长度都满足该要求才会保留。
#' @param threads: 并行线程数目。一般默认为20
#' @param extraParameter 自定义扩展参数字符串，可以加入不在函数设定参数内的运行参数，默认为NULL。输入需要完全按照Trim Galore参数组合方式排列，如"--suppress_warn"
#' @param trim5 强制从5'端剪切的碱基数，默认NULL
		# The option --hardtrim5 INT allows you to hard-clip sequences from their 3' end. This
		# option processes one or more files (plain FastQ or gzip compressed files) and produces
		# hard-trimmed FastQ files ending in .{INT}bp_5prime.fq(.gz). This is useful when you want
		# to shorten reads to a certain read length. Here is an example:
		# before:         CCTAAGGAAACAAGTACACTCCACACATGCATAAAGGAAATCAAATGTTATTTTTAAGAAAATGGAAAAT
		# --hardtrim5 20: CCTAAGGAAACAAGTACACT
#' @param trim3 强制从3'端剪切的碱基数，默认NULL
		# The option --hardtrim3 INT allows you to hard-clip sequences from their 5' end. This
		# option processes one or more files (plain FastQ or gzip compressed files) and produces
		# hard-trimmed FastQ files ending in .{INT}bp_3prime.fq(.gz). We found this quite useful
		# in a number of scenarios where we wanted to removed biased residues from the start of
		# sequences. Here is an example :
		# before:         CCTAAGGAAACAAGTACACTCCACACATGCATAAAGGAAATCAAATGTTATTTTTAAGAAAATGGAAAAT
		# --hardtrim3 20:
#' @return trim galore质量处理后的文件。如果为双末端测序，则输出为1_val_1.fq.gz/2_val_2.fq.gz结尾文件；如果为单末端测序，则输出为trimmed.fq.gz结尾文件

#' @note
#' Trim Galore当前使用版本为0.4.4，为2017年3月24发布
#' 函数内部内嵌了cutadapt/trim galore/parallel软件的路径，都在/pub5/xiaoyun/BioSoftware 目录下，运行时注意检查是否存在
#### 接头处理
#' Trim Galore能够处理3种接头类型：Illumina(AGATCGGAAGAGC)、Small RNA(TGGAATTCTCGG)、Nextera(CTGTCTCTTATA)，默认为illumina类型接头。
#' 如果没有指定接头序列，Trim Galore能够通过检测前1million read的前12~13bp来自动识别接头类型。当前采用的是自动检测接头模型。

#### 环境变量冲突
#' 由于是采用R来执行linux命令，所以会出现由于环境变量问题导致程序出现问题：
#' 如[1] "Trim Galore start..."
#  sh: cat: command not found
#  /usr/bin/env: perl: No such file or directory
#  sh: rm: command not found
#' 通常需要退出R，重新进入R即可

#' example
#' 单末端
#' trimGalore(fq.files = "/seq/test/single/example.fastq.gz", outDir = "/seq/test/single", pairEND = FALSE)
#' 双末端
#' trimGalore(fq.files = "/seq/test/single/example.fastq.gz", outDir = "/seq/test/paired", pairEND = TRUE)

trimGalore <- function(fq.files=NULL, outDir=NULL, pairEND=FALSE, is.phred33Encoding = TRUE, pattern = "fastq.gz", q = 20, length = 20, threads = 20, trim5=NULL, trim3=NULL, extraParameter = NULL){
	# path_to_cutadapt <- "/pub5/xiaoyun/BioSoftware/Python-2.7.12/bin/cutadapt"
	# 导入指定的环境变量
	# Date:  Sat Apr 13 11:20:39 2019 ------------------------------
	# Author: ZGX ; Descrp: 该命令会干扰其他需要调用外部命令的函数，而且更新环境变量之后并不需要进行这些设置。更新方法见：http://210.46.85.145/showtopic-2340.aspx
	# system("export PATH=$PATH:/pub5/xiaoyun/BioSoftware/Python-2.7.12/bin")
	# system("export PYTHONPATH=$PYTHONPATH:/pub5/xiaoyun/BioSoftware/Python-2.7.12/lib/python2.7:/pub5/xiaoyun/BioSoftware/Python-2.7.12/lib/python2.7/site-packages")

	# 使用GNU Parallel工具来实现并行
	# -j 表示并行jobs的数量
	parallel_trimGalore <- paste("parallel -j", threads, "trim_galore", sep = " ")

	# 建立输出目录
	checkDir(outDir)

	# 主要参数设置
	if(is.phred33Encoding){
		# Date:  Sat Apr 13 11:20:39 2019 ------------------------------
		# Author: ZGX ; Descrp: 该命令会干扰其他需要调用外部命令的函数，而且更新环境变量之后并不需要进行这些设置。更新方法见：http://210.46.85.145/showtopic-2340.aspx
		parameterSet <- paste(" --phred33", "-q", q, "--length", length, "--no_report_file", sep = " ")
	}else{
		parameterSet <- paste(" --phred64", "-q", q, "--length", length, "--no_report_file", sep = " ")
	}

	# 强制剪切5'端的碱基
	if(!is.null(trim5))
		parameterSet <- paste(parameterSet, "--hardtrim3", trim5)

	# 强制剪切3'端的碱基
	if(!is.null(trim3))
		parameterSet <- paste(parameterSet, "--hardtrim5", trim3)

	# 加入扩展参数
	if(!is.null(extraParameter)){
		parameterSet <- paste(parameterSet, extraParameter, sep = " ")
	}

	fq.files <- gsub(paste0(".", pattern, "$"), "", fq.files)
	fq.files <- unique(gsub(paste0("_[12]", "$"), "", fq.files))

	# 输出文件便于并行程序调用
	tmpFile <- file.path(outDir, "sampleInfo.txt")
	write.table(fq.files, file = file.path(outDir, "sampleInfo.txt"), col.names = F, row.names = F, quote = F, sep = "\n")

	if(!file.exists(tmpFile)){
		stop("无法建立可使用的sampleInfo文件，请检查", outDir, "是否有写入权限或fastq文件是否是", pattern, "模式")
	}
	# 双末端
	if(pairEND){
		parameterSet <- paste(" --paired", parameterSet, sep = " ")
		tg.command <- paste("cat ", tmpFile, " | ", parallel_trimGalore, parameterSet, " -o ", outDir, " {}\\_1.", pattern, " {}\\_2.", pattern, sep = "")
	}else{
		tg.command <- paste("cat ", tmpFile, " | ", parallel_trimGalore, parameterSet, " -o ", outDir, " {}\\.", pattern, sep = "")
	}

	print(tg.command)
	print("Trim Galore start...")
	system(tg.command)

	# 删除sampleInfo
	if(file.exists(tmpFile)){
		system(paste("rm", tmpFile, sep = " "))
	}
}
