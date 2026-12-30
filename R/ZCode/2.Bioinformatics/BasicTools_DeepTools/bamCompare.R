#' @TODO 利用 DeepTools 计算 treatment/control 信号强度，并输出bigwig文件（需要再看，，，，）
#' @param chip, input 输入文件，分别为 treatment 和 control
#' @param output 输出文件，设置为 NULL，将自动查找路径中的 2.BOWTIE 并输出到 4.GenomeBrowser
#' @param extendReads， read延伸长度，设置为 NULL 不延伸；否则设置延伸长度，例如 extendReads=147
#' @returnType list
#' @return 运行结果和指令
#'
#' @author 张冠雄
#
# 注意，这个在使用的时候，发现似乎会受到测序深度的影响，因此不同样本间bamcompare的结果似乎不具有可比性
# 因此在计算ChIP-seq的信号时候，需要用bamcoverage分别计算IP和Input的RPKM，然后再求比值
#
#
bamCompare <- function(chip=NULL, input=NULL, output=NULL, extendReads=150, ignoreDuplicates=TRUE,
  effectiveGenomeSize="hg19", normalizeUsing="RPKM", operation="ratio", pseudocount=0.001, bs=50, threads=24){
  if(is.null(output)){
    output <- gsub("/2.BOWTIE/", "/4.GenomeBrowser/", chip)
    output <- gsub("bam$", "bw", output)
  }
  checkDir(dirname(output))
  bamCompareCmd <- ""
  # --scaleFactorsMethod None 会导致测序深度有较大差异的时候，样本间不可比较
  # 比如 MDAMB231测序深度30M，HMEC测序深度100M，那么结果将显示出在MDAMB231中，呈现完全低于HMEC的情况
  if(is.null(extendReads)){
    # bamCompare  treatment.bam  control.bam -o log2ratio.bw
    bamCompareCmd <- paste0("bamCompare -b1 ", chip, " -b2 ",input, " -o ", output, " --scaleFactorsMethod None --effectiveGenomeSize 2864785220 --normalizeUsing RPKM --operation ", operation, " -p ", threads, " --pseudocount ", pseudocount, " --binSize ", bs)
    # Related to the last point, setting --normalizeUsing to anything other than None will result in an error unless --scaleFactorsMethod None is also used. This is to prevent people from accidentally getting unintended normalization.
  }else{
    bamCompareCmd <- paste0("bamCompare -b1 ", chip, " -b2 ",input, " -o ", output, " --scaleFactorsMethod None --effectiveGenomeSize 2864785220 --normalizeUsing RPKM --operation ", operation, " -p ", threads, " --pseudocount ", pseudocount, " --extendReads ", extendReads, " --binSize ", bs)
  }
  if(ignoreDuplicates)
    bamCompareCmd <- paste(bamCompareCmd, "--ignoreDuplicates", sep=" ")
  runRes <- system(bamCompareCmd)
  return(list(runRes=runRes, bamCompareCmd=bamCompareCmd))
}


bamCompare2 <- function(chip=NULL, input=NULL, output=NULL, extendReads=150, ignoreDuplicates=TRUE,
  effectiveGenomeSize="hg19", normalizeUsing="RPKM", operation="ratio", pseudocount=0.001, bs=50, threads=24){
  if(is.null(output)){
    output <- gsub("/2.BOWTIE/", "/4.GenomeBrowser/", chip)
    output <- gsub("bam$", "bw", output)
  }
  checkDir(dirname(output))
  bamCompareCmd <- ""
  # --scaleFactorsMethod None 会导致测序深度有较大差异的时候，样本间不可比较
  # 比如 MDAMB231测序深度30M，HMEC测序深度100M，那么结果将显示出在MDAMB231中，呈现完全低于HMEC的情况
  if(is.null(extendReads)){
    # bamCompare  treatment.bam  control.bam -o log2ratio.bw
    bamCompareCmd <- paste0("bamCompare -b1 ", chip, " -b2 ",input, " -o ", output, " --scaleFactorsMethod readCount --effectiveGenomeSize 2864785220 --operation ", operation, " -p ", threads, " --pseudocount ", pseudocount, " --binSize ", bs)
    # Related to the last point, setting --normalizeUsing to anything other than None will result in an error unless --scaleFactorsMethod None is also used. This is to prevent people from accidentally getting unintended normalization.
  }else{
    bamCompareCmd <- paste0("bamCompare -b1 ", chip, " -b2 ",input, " -o ", output, " --scaleFactorsMethod readCount --effectiveGenomeSize 2864785220 --operation ", operation, " -p ", threads, " --pseudocount ", pseudocount, " --extendReads ", extendReads, " --binSize ", bs)
  }
  if(ignoreDuplicates)
    bamCompareCmd <- paste(bamCompareCmd, "--ignoreDuplicates", sep=" ")
  runRes <- system(bamCompareCmd)
  return(list(runRes=runRes, bamCompareCmd=bamCompareCmd))
}
# --scaleFactorsMethod
