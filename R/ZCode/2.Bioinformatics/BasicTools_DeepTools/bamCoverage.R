#' @TODO 利用 DeepTools 计算给定 bam 信号强度，并输出bigwig文件
#' @param input， 输入文件，长度必须为 1
#' @param output， 输出文件，设置为 NULL，将自动查找路径中的 2.BOWTIE 并输出到 4.GenomeBrowser
#' @param extendReads， read延伸长度，设置为 NULL 不延伸；否则设置延伸长度，例如 extendReads=147
#' @returnType list
#' @return 运行结果和指令
#'
#' @author 张冠雄
#d
bamCoverage <- function(input=NULL, output=NULL, extendReads=NULL, effectiveGenomeSize="hg19", bs=50, ignoreDuplicates=TRUE, threads=24){
  if(is.null(output)){
    output <- gsub("/2.BOWTIE/", "/4.GenomeBrowser/", input)
    output <- gsub("bam$", "bw", output)
  }
  checkDir(dirname(output))
  if(effectiveGenomeSize=="hg19"){
    effectiveGenomeSize <- 2864785220
  }
  bamCoverageCmd <- ""
  if(is.null(extendReads)){
    bamCoverageCmd <- paste0("bamCoverage -b ", input, " -o ", output, " --effectiveGenomeSize ", effectiveGenomeSize, " --normalizeUsing RPKM -p ", threads, " --binSize ", bs)
  }else{
    bamCoverageCmd <- paste0("bamCoverage -b ", input, " -o ", output, " --effectiveGenomeSize ", effectiveGenomeSize, " --normalizeUsing RPKM -p ", threads, " --extendReads ", extendReads, " --binSize ", bs)
  }
  if(ignoreDuplicates)
    bamCoverageCmd <- paste(bamCoverageCmd, "--ignoreDuplicates", sep=" ")
  runRes <- system(bamCoverageCmd)
  return(list(runRes=runRes, bamCoverageCmd=bamCoverageCmd))
}

# http://deeptools.readthedocs.io/en/develop/content/feature/effectiveGenomeSize.html
# Genome	Effective size
# GRCh37	2864785220
# GRCh38	2913022398
# GRCm37	2620345972
# GRCm38	2652783500
# dm3	162367812
# dm6	142573017
# GRCz10	1369631918
# WBcel235	100286401
