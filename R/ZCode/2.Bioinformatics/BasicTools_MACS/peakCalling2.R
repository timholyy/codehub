#' @TODO peaks calling by MACS 2
#

#' @param  chip.file, input.file, 输入文件，分别对应 chip 和 input

#' @param  bandWidth, fragment size
# The band width which is used to scan the genome ONLY for model building.
# You can set this parameter as the sonication fragment size expected from wet experiment.
# The previous side effect on the peak detection process has been removed. So this parameter only affects the model building.

#' @param  genome, 参考基因组
# It's the mappable genome size or effective genome size which is defined as the genome size which can be sequenced.
# Because of the repetitive features on the chromsomes, the actual mappable genome size will be smaller than the original size, about 90% or 70% of the genome size.
# The default hs -- 2.7e9 is recommended for UCSC human hg18 assembly. Here are all precompiled parameters for effective genome size:
# hs(hg18):	2.7e9
# mm:	1.87e9
# ce:	9e7
# dm:	1.2e8
# 2.6e9, the value for hg19
#' @param  fileType, 文件格式，注意 single 和 paired layout 是通过这个控制的
# -f/--format FORMAT
# Format of tag file, can be "ELAND", "BED", "ELANDMULTI", "ELANDEXPORT", "ELANDMULTIPET" (for pair-end tags), "SAM", "BAM", "BOWTIE", "BAMPE" or "BEDPE".
# Default is "AUTO" which will allow MACS to decide the format automatically.
# "AUTO" is also usefule when you combine different formats of files.
# Note that MACS can't detect "BAMPE" or "BEDPE" format with "AUTO", and you have to implicitly specify the format for "BAMPE" and "BEDPE".

#' @param  broad 是否 broad peaks
# 如果设置 broad=TRUE，将会返回两个文件，其一为 broad，

#' @param  nomodel 是否跳过 shifting model 构建
# MACS2 默认构建 shifting model 来移动两个峰，可以通过设置 --nomodel & --extsize 参数跳过 shifting model 的构建，一般情况下不推荐使用。
# --nomodel
# While on, MACS will bypass building the shifting model.

#' @param  extsize 只有在 nomodel=TRUE 时才有用，在跳过 shifting model 构建之后，将 read 以 5'>3' 方向扩展多少碱基
# 扩展的长度和 fragment 长度一致
# --extsize
# While '--nomodel' is set, MACS uses this parameter to extend reads in 5'->3' direction to fix-sized fragments.
# For example, if the size of binding region for your transcription factor is 200 bp, and you want to bypass the model building by MACS, this parameter can be set as 200.
# This option is only valid when --nomodel is set or when MACS fails to build model and --fix-bimodal is on.

# 对 MACS2 的额外参数说明
# MFOLD, -m:
# 这个参数一般不用动
# This parameter is used to select the regions within MFOLD range of high-confidence enrichment ratio against background to build model.
# The regions must be lower than upper limit, and higher than the lower limit of fold enrichment.
# DEFAULT:5,50 means using all regions not too low (>5) and not too high (<50) to build paired-peaks model.
# If MACS can not find more than 100 regions to build model, it will use the --extsize parameter to continue the peak detection ONLY if --fix-bimodal is set.
#
#' @returnType character
#' @return outDir
#'
#' @author ZGX
#
# 注意：
# If we use MACS2 do we need to remove duplicate sequences with samtools rmdup ?
# Correct, since MACS2 will ignore them anyway you don't need to remove them.
#
#
#
#
peaksCalling2 <- function(chip.file=NULL, input.file=NULL, outDir=NULL, bandWidth=200, fileType=c("BAM", "BAMPE", "SAM"), broad=FALSE, genome="hs", nomodel=FALSE, extsize=200, macs2=TRUE, mfold=c(5,50), onlyCmd=FALSE){
  # 建立输出目录
  if(is.null(outDir))
    outDir <- paste(gsub("2.BOWTIE.*", "", chip.file), "5.MACS", sep="")
  # 确保输出目录存在且可写
  checkDir(outDir)
  # 输出前缀为 .bam 文件的名字
  outPrefix <- paste(outDir, gsub("\\.bam", "", basename(chip.file)), sep="/")
  # 构建运行指令
  runCmd <- ""
	if(is.null(input.file)){
		if(macs2)
		  runCmd <- paste0("macs2 callpeak -t ", chip.file, " -n ", outPrefix, " --bw ", bandWidth, " -m ", mfold[1], " ", mfold[2], " -f ", fileType[1], " -g ", genome)
		else
		  runCmd <- paste0("macs -t ", chip.file, " -n ", outPrefix, " --bw ", bandWidth, " -m ", mfold[1], " ", mfold[2], " -f ", fileType[1], " -g ", genome)
	}else{
		if(macs2)
		  runCmd <- paste0("macs2 callpeak -t ", chip.file, " -c ", input.file, " -n ", outPrefix, " --bw ", bandWidth, " -m ", mfold[1], " ", mfold[2], " -f ", fileType[1], " -g ", genome)
		else
		  runCmd <- paste0("macs -t ", chip.file, " -c ", input.file, " -n ", outPrefix, " --bw ", bandWidth, " -m ", mfold[1], " ", mfold[2], " -f ", fileType[1], " -g ", genome)
	}
  # 是否 broad
  if(broad)
    runCmd <- paste(runCmd, "--broad")
  if(nomodel)
    runCmd <- paste(runCmd, "--nomodel --extsize", extsize)
  # 运行指令
  print(runCmd)
  if(!onlyCmd)
    system(runCmd)
  return(list(outDir=outDir, runCmd=runCmd))
}

# MACS2 输出文件


# NAME_peaks.xls
########################################
# a tabular file which contains information about called peaks. Information include:
# chromosome name
# start position of peak
# end position of peak
# length of peak region
# absolute peak summit position
# pileup height at peak summit, -log10(pvalue) for the peak summit (e.g. pvalue =1e-10, then this value should be 10)
# fold enrichment for this peak summit against random Poisson distribution with local lambda, -log10(qvalue) at peak summit
# Coordinates in XLS is 1-based which is different with BED format.


# NAME_peaks.narrowPeak
#######################################
# BED6+4 format file which contains the peak locations together with peak summit, pvalue and qvalue.
# You can load it to UCSC genome browser. Definition of some specific columns are:
# The file can be loaded directly to UCSC genome browser.
# Remove the beginning track line if you want to analyze it by other tools.
#
# 5th: integer score for display
# 7th: fold-change
# 8th: -log10pvalue
# 9th: -log10qvalue
# 10th: relative summit position to peak start


# NAME_summits.bed
#######################################
# in BED format, which contains the peak summits locations for every peaks.
# The 5th column in this file is -log10pvalue the same as NAME_peaks.bed.
# If you want to find the motifs at the binding sites, this file is recommended.
# The file can be loaded directly to UCSC genome browser.
# Remove the beginning track line if you want to analyze it by other tools.


# NAME_peaks.broadPeak
#######################################
# is in BED6+3 format which is similar to narrowPeak file, except for missing the 10th column for annotating peak summits.


# NAME_peaks.gappedPeak
#######################################
# is in BED12+3 format which contains both the broad region and narrow peaks.
# The 5th column is 10*-log10qvalue, to be more compatible to show grey levels on UCSC browser.
# Tht 7th is the start of the first narrow peak in the region, and the 8th column is the end.
# The 9th column should be RGB color key, however, we keep 0 here to use the default color, so change it if you want.
# The 10th column tells how many blocks including the starting 1bp and ending 1bp of broad regions.
# The 11th column shows the length of each blocks, and 12th for the starts of each blocks.
# 13th: fold-change, 14th: -log10pvalue, 15th: -log10qvalue.
# The file can be loaded directly to UCSC genome browser.


# NAME_model.r
#######################################
# is an R script which you can use to produce a PDF image about the model based on your data.
# Then a pdf file NAME_model.pdf will be generated in your current directory.


# The .bdg files
#######################################
# are in bedGraph format which can be imported to UCSC genome browser or be converted into even smaller bigWig files.
# There are two kinds of bdg files: treat_pileup, and control_lambda.
