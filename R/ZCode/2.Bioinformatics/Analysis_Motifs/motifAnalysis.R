#' @TODO 对基因组区间进行motif分析
#' @param inputRegions 输入区间集合
#' @param outputPrefix 输出前缀，例如/path/HOTAIR，则输出包括/path/HOTAIR.bed等文件，以及一个/path/HOTAIR目录，该目录中包含motif结果
#' @param inputRegionsFile 默认为空，但如果已经有这样一个文件的话，直接输入这个文件的路径
#' @param method 支持 MEME 和 HOMER
#' @param threads 线程数
#' @param genome 基因组版本，目前支持hg19
#' @returnType list
#' @return runRes，运行结果，若运行成功，则为0，否则运算出错
#'         runCmd，运行指令
#'
#' @author ZGX
#
motifAnalysis <- function(inputRegions=NULL, outputPrefix=NULL, inputRegionsFile=NULL, method=c("MEME", "HOMER"), threads=16, genome="hg19"){
  checkDir(dirname(outputPrefix))
  if(is.null(inputRegionsFile)){
    inputRegionsFile <- paste0(outputPrefix, ".bed")
    writeTable(inputRegions, inputRegionsFile)
  }
  if(method[1]=="MEME"){
    fastaFile <- ""
    if(genome=="hg19"){
      fastaFile <- "/pub5/xiaoyun/BioSoftware/bowtie/indexes/hg19.fa"
    }
    regionsFastqFile <- gsub("bed$", "fa", inputRegionsFile)
    getFastaCmd <- paste0("bedtools getfasta -fi ", fastaFile, " -bed ", inputRegionsFile, " -fo ", regionsFastqFile)
    getFastaRes <- system(getFastaCmd)
    runCmd <- paste0("meme ", regionsFastqFile, " -dna -revcomp -maxsize 320000000 -p ", threads, " -o ", outputPrefix, " -w 12")
    runRes <- system(runCmd)
  }
  if(method[1]=="HOMER"){
    runCmd <- paste0("findMotifsGenome.pl ", inputRegionsFile, " ", genome, " ", outputPrefix, " -size 200 -mask -basic -fdr 0.05 -p ", threads)
    runRes <- system(runCmd)
  }
  return(list(runRes=runRes, runCmd=runCmd))
}
