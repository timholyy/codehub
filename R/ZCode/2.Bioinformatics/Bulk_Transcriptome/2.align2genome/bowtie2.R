#' @TODO bowtie2转换fastq文件到bam，注意每次只能处理一个样本
#' @param fastqFiles， 输入 fastq 文件路径
#' 该变量可以是一个字符串向量
#' 需要注意的是，如果双末端，且多个SRR，则需要按照SRR顺序排列好，例如
#' srr1_1, srr1_2
#' 如果不是双末端，则所有的 fastq 文件会被当成多个 run， 输入到 bowtie 中
#' srr1, srr2, srr3
#' @param outFile， 输出文件前缀
#' @param assembly， 比对基因组
#' @param pairEND， 是否双末端
#' @returnType character
#' @return 返回值是 bam 文件的输出目录
#' @author ZGX
# 
bowtie2 <- function(fastqFiles=NULL, outDir=NULL, nameSRR=FALSE, pairEND=FALSE, assembly="hg19", threads=12, alignMode="--end-to-end", preset="--fast-local", cusSet=NULL){
  ## 如果有fastq文件
  if(is.null(outDir)){
    outDir <- unique(gsub("1.SRA.*", "2.BOWTIE", fastqFiles))
  }
  checkDir(outDir)
  #fastqFile <- paste(outDir, paste(gsub(".sra", "", gsub(".*/1.SRA/", "", sraFile)), "_1.fastq", sep=""), sep="/")
  #fastqFiles <- "/pub5/xiaoyun/BigData/Temp/ChIRP/MDA-MB-231/HOTAIR/GSE31332_GSM820433_GSM820435/fastq/SRR360705.fastq"
  #fastqFiles <- "/pub5/xiaoyun/BigData/Temp/ChIRP/MDA-MB-231/input/GSM820435/fastq/SRR360707.fastq"
  if(nameSRR){
    # 以 SRR ID 为名
    outFile <- unique(gsub("_.*", "", gsub("\\.fastq.gz$", "", gsub("\\.fastq$", "", basename(fastqFiles)))))
  }else{
    # 以 GSM ID 为名
    outFile <- unique(basename(dirname(dirname(dirname(fastqFiles)))))
  }
  prefixStr <- paste(outDir, outFile, sep="/")
  # 考虑一个样本多个 run 的情况，并将多个run合并
  if(pairEND){
    # pair-end
    # 提取对应文件
    pairedIdx_1 <- seq(1, length(fastqFiles), by=2)
    pairedIdx_2 <- setdiff(1:length(fastqFiles), pairedIdx_1)
    # 组合对应的 run
    file_1 <- paste(fastqFiles[pairedIdx_1], collapse=",")
    file_2 <- paste(fastqFiles[pairedIdx_2], collapse=",")
    bowtie2_core(file_1=file_1, file_2=file_2, outPrefix=prefixStr, assembly=assembly, threads=threads, alignMode=alignMode, preset=preset, cusSet=cusSet)
  }else{
    # single
    fastqFile <- paste(fastqFiles, collapse=",")
    bowtie2_core(file_1=fastqFile, file_2=NULL, outPrefix=prefixStr, assembly=assembly, threads=threads, alignMode=alignMode, preset=preset, cusSet=cusSet)
  }
  return(outDir)
}

#
#
#
## bowtie2
# ref: http://bowtie-bio.sourceforge.net/bowtie2/manual.shtml
#

#@@ file_1=NULL, file_2=NULL
# 输入的 fastq 文件
# 对应 bowtie2 参数 -1, -2
# 如果是 paired-end 数据，则 file_2 必须指定，否则将按照 single-end 执行
# file_1, file_2 均可同时输入多个 fastq 文件（逗号分隔），以将多个 run 的文件合并为一个结果文件（sam/bam）
# paired-end 情况时，需要注意 file_1, file_2 的顺序。例如，flyA_1.fq,flyB_1.fq; flyA_2.fq,flyB_2.fq

#@@ outPrefix=NULL
# 输出文件前缀，包含路径和文件名
# 对应 bowtie2 参数 -S
# 若 outPrefix=/pub5/xxx，则输出的文件为 /pub5/xxx.sam
#

#@@ inputType=c("-q", "-f")，输入为 fastq 或 fasta
#

#@@ assembly="hg19" :
# 比对的参考基因组，默认为 hg19
# 对应 bowtie2 参数 -x
# 对应 bowtie2/indexes 目录
#

#@@ alignMode=c("--end-to-end", "--local")
# bowtie2 提供两种 mode： "--end-to-end", "--local"
# 默认为 "--end-to-end"
# 这种情况下 BOWTIE 2  进行 end-to-end 比对，即使用 read 的所有碱基去比对，也被称为 untrimmed/unclipped 比对
# By default, Bowtie 2 performs end-to-end read alignment.
# That is, it searches for alignments involving all of the read characters.
# This is also called an "untrimmed" or "unclipped" alignment.
# 而 local 模式将使用 read 的一部分去比对
# BOWTIE2 将自动的去掉 read 的一端或两端的一部分碱基，如果这样做能够获得最大的 alignment score
# When the --local option is specified, Bowtie 2 performs local read alignment.
# In this mode, Bowtie 2 might "trim" or "clip" some read characters from one or both ends of the alignment if doing so maximizes the alignment score.
#
# 可能这两个模式用起来很困惑，简述于下：
# end-to-end 无疑是更可信的，因为它使用了全长的 read
# 但是这个模式，要求事先进行质量控制，去掉接头什么的
#
# local模式，允许你不经质量控制就输入进去
# 但是由于其使用 read 的一部分去匹配
# 可能会导致更高的 alignment score，但却是错误的 location
# 因此，推荐使用 end-to-end 模式
#

#@@ preset=c("--sensitive", "--fast", "--very-sensitive", "--fast-local", "--sensitive-local", "--very-sensitive-local")
# preset 是官方推荐的参数组合，是sensitive和fast的几种平衡选择
# bowtie2 "end-to-end" 和 "local" mode 的默认分别为 "--sensitive" 和 "--sensitive-local"。
# preset实际上是对五个参数的预先设置，以 --very-sensitive 作为例子说明
# --very-sensitive 等价于 -D 20 -R 3 -N 0 -L 20 -i S,1,0.50 其中，
# -D <int>，直到 <int> 个连续的种子延伸失败后，Bowtie2终止当前的搜索，默认15。
#	种子延伸失败指的是没有产生一个新的更好的或者同等好的比对
#	这个限制在设置 -k 或 -a 后，会自动的校正（automatically adjusted up）
# -R <int>，重新设定种子的最多次数，默认为2
# -N <int>，在一个种子比对中允许错配的碱基数，只能设为0或1。速度上0比1快很多，但敏感性较低。默认为0。
# -L <int>，种子长度，越小越慢，但增加敏感性，默认为20。
# -i <func>，在多种子比对时，提取种子的间隔。
# 对于长的read，最好使用更长的间隔，因此通过一个基于 read length 的函数来确定间隔（interval）。
#	对于此参数，我们以 -i S,1,2.5 为例
# 则 interval 函数为 f(x) = 1 + 2.5 * sqrt(x)
# 其中，x 为 read length
# 那么，种子将按照如下方式取得
# Read:      TAGCTACGCTCTACGCTATCATGCATAAAC
# Seed 1 fw: TAGCTACGCT
# Seed 1 rc: AGCGTAGCTA
# Seed 2 fw:       CGCTCTACGC
# Seed 2 rc:       GCGTAGAGCG
# Seed 3 fw:             ACGCTATCAT
# Seed 3 rc:             ATGATAGCGT
# Seed 4 fw:                   TCATGCATAA
# Seed 4 rc:                   TTATGCATGA
#

#@@ cusSet 自定义输入参数  "--rg-id SN --rg SM:SN --rg PU:SN --rg PL:ILLUMINA --rg LB:SN"

#@@ isBAM， 是否将返回的 sam 转换为 bam
#

# paried_Mode，Paired-end 选项，双末端 mate 的方向限制，可选 --fr/--rf/--ff，默认为 --fr，适用于 Illumina Paired-end Sequencing
# The upstream/downstream mate orientations for a valid paired-end alignment against the forward reference strand.
# E.g., if --fr is specified and there is a candidate paired-end alignment where mate 1 appears upstream of the reverse complement of mate 2 and the fragment length constraints (-I and -X) are met, that alignment is valid.
# Also, if mate 2 appears upstream of the reverse complement of mate 1 and all other constraints are met, that too is valid.
# --rf likewise requires that an upstream mate1 be reverse-complemented and a downstream mate2 be forward-oriented.
# --ff requires both an upstream mate 1 and a downstream mate 2 to be forward-oriented.
#

#
# 测试
# f1 <- "/pub5/xiaoyun/BigData/Temp/LncChrom/Human/V852/ChIRP-seq/DACOR1/GSE58989/GSM1854427/1.SRA/fastq/SRR2163620_1.fastq"
# f2 <- "/pub5/xiaoyun/BigData/Temp/LncChrom/Human/V852/ChIRP-seq/DACOR1/GSE58989/GSM1854427/1.SRA/fastq/SRR2163620_2.fastq"
# outfile <- "/pub6/temp/lncRNATarPattern/SRX996325/SRR1975007/abc"
# bowtie2_core(file_1=f1, file_2=f2, outPrefix=outfile, threads=48)

# f1 <- "/pub5/xiaoyun/BigData/Temp/LncChrom/Human/H1/ChIRP-seq/7SK/GSE69141/GSM1693798/1.SRA/fastq/SRR2036984.fastq"
# outfile <- "/pub6/temp/lncRNATarPattern/SRX996325/test"
# bowtie2_core(file_1=f1, outPrefix=outfile, threads=48)


bowtie2_core <- function(file_1=NULL, file_2=NULL, outPrefix=NULL, inputType=c("-q", "-f"), assembly="hg19", alignMode=c("--end-to-end", "--local"), preset=c("--sensitive", "--fast", "--very-sensitive", "--fast-local", "--sensitive-local", "--very-sensitive-local"), cusSet=NULL, paried_Mode=c("--fr", "--rf", "--ff"), isBAM=TRUE, threads=18){
	# BOWTIE2 命令
	runCmd <- "/pub5/xiaoyun/BioSoftware/bowtie2/bowtie2 -x /pub5/xiaoyun/BioSoftware/bowtie2/indexes/"
	# 设定 assembly
	runCmd <- paste0(runCmd, assembly)
	# BOWTIE2 命令的后半部分
	runCmd_suffix <- inputType[1]
	if(is.null(preset)){
		runCmd_suffix <- paste(runCmd_suffix, alignMode[1], cusSet, "-p", threads)
	}else{
		runCmd_suffix <- paste(runCmd_suffix, alignMode[1], preset[1], "-p", threads)
	}
	#"bowtie2 lambda_virus -U $BT2_HOME/example/reads/reads_1.fq -S eg1.sam"
	if(is.null(file_2)){
		# 单末端(unpaired reads)
		input <- paste("-U", file_1, sep=" ")
		runCmd <- paste(runCmd, input, "-S", paste0(outPrefix, ".sam"), runCmd_suffix)
	}else{
		# 双末端
		input <- paste("-1", file_1, "-2", file_2, sep=" ")
		runCmd <- paste(runCmd, input, "-S", paste0(outPrefix, ".sam"), runCmd_suffix, paried_Mode[1])
	}
	print(runCmd)
	system(command=runCmd)
	# if(any(file.exists(paste0(outPrefix, ".sam"))) && file.size(paste0(outPrefix, ".sam"))>1000){
	# 	print("SAM File exists... ")
	# 	print("The size of this SAM file is:")
	# 	print(file.size(paste0(outPrefix, ".sam")))
	# 	print("Next...")
	# }else{
	# 	# 打印并执行 BOWTIE2 命令
	# 	print(runCmd)
	# 	system(command=runCmd)
	# }
	# 将 BOWTIE2 返回的 sam 转换为 bam
	if(isBAM){
		samtoolsCmd_prefix <- "/pub5/xiaoyun/BioSoftware/Samtools/bin/samtools"
		bamFile <- paste(outPrefix,".bam", sep="")
		samFile <- paste(outPrefix,".sam", sep="")
		# if(any(file.exists(bamFile)) && file.size(bamFile)>1000){
		# 	print("BAM File exists... ")
		# 	print("The size of this BAM file is:")
		# 	print(file.size(bamFile))
		# 	print("Next...")
		# }else{
			# 转换 sam 为 bam 文件
			# samtools view -S -b -o my.bam my.sam
			convCmd <- paste(samtoolsCmd_prefix, "view -S -b", "-o", bamFile, samFile)
			print(convCmd)
			system(command=convCmd)
			# 排序 bam 文件
			# samtools sort my.bam my.sorted
			# -m, Approximately the maximum required memory per thread, specified either in bytes or with a K, M, or G suffix. [768 MiB]
			sortCmd <- paste(samtoolsCmd_prefix, "sort -m 7000000000", paste0(outPrefix, ".bam"), outPrefix)
			print(sortCmd)
			system(command=sortCmd)
			# 为 bam 文件添加索引
			# samtools index my.sorted.bam
			indexCmd <- paste(samtoolsCmd_prefix, "index", paste0(outPrefix, ".bam"))
			print(indexCmd)
			system(command=indexCmd)
			# print(paste(samtoolsCmd_prefix, "sort -m 1000000000", paste(outPrefix,".bam", sep=""), outPrefix, sep=" "))
			# print(paste(samtoolsCmd_prefix, "index", paste(outPrefix,".bam", sep="")))
		# }
	}
	return(dirname(outPrefix))
}
