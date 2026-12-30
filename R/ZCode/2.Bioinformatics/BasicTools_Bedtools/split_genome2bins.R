#' @TODO 将全基因拆分为windowSize个基因组区间或特定大小的区间
# inputBed, 
# genome, bedtools.hg19Genome
# windowSize, 
# windowNumber, 
# step, 
# 返回值是fastq文件的输出目录
split_genome2bins <- function(inputBed=NULL, output=NULL, genome=NULL, windowSize=1000, windowNumber=NULL, step=NULL){
  if(is.null(output) || is.null(genome)){
    print("Error, no output")
    return(0)
  }
  if(is.null(inputBed)){
    # set high penalty for scientific display
    # 否则，当windowSize为10000时，语句会变成 -w 1e+05
    options("scipen"=15)
    runCmd <- paste(bedtoolsPath, "bedtools makewindows -g ", bedtools.hg19Genome, " -w ", windowSize, " > ", output, sep="")
    print(runCmd)
    print("running...")
    system(runCmd)
    print("split windows complete ...")
    return(output)
  }
}
