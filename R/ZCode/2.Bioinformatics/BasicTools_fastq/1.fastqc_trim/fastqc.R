#' @TODO 质量控制-fastqc

#' @param input 输入fastq文件路径
#' @param inputDir 输入fastq文件目录，迭代搜索目录中所有的fastq或fastq.gz文件
#' @param filePattern 用于输入inputDir时扫描fastq文件的格式，默认是fastq.gz，可选c("fastq.gz$", "fastq$")
#' @param outDir 输出目录，必须指定，形如/IJob/J36/Data/SRA018951/SRX021401
#' @returnType character
#' @return 运行指令

fastqc <- function(input=NULL, inputDir=NULL, outDir=NULL, filePattern=c("fastq.gz$", "fastq$"), threads=20){
  # 拼接命令，多线程
  runCmd <- paste("fastqc -t", threads)
  # 是否输入的是目录，如果是，则忽略input的值
  if(!is.null(inputDir)){
    # outDir <- "/IJob/J36/Data/SRP002535/quality"
    # inputDir <- "/IJob/J36/Data/SRA018951/SRX021401"
    input <- list.files(inputDir, recursive=TRUE, full.names=TRUE, pattern=filePattern[1])
  }
  # 拼接命令，输入文件
  runCmd <- paste(runCmd, input)
  # 拼接命令，输出目录
  runCmd <- paste(runCmd, "-o", outDir)
  # fastqc -t 20 /IJob/J36/Data/SRP074289/results/fastq/SRR3472603_2.fastq.gz -o /IJob/J36/Data/SRP074289/results/QualityControl
  # 确保输出目录存在
  checkDir(outDir)
  for(i in 1:length(runCmd)){
    # 运行第i个
    idxTmp <- paste0(i, "/", length(runCmd))
    # 输出屏幕信息
    print(paste("Running for", idxTmp, "::", input[i], "..."))
    # 运行
    system(runCmd[i])
  }
  return(runCmd)
}
