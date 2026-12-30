#' @TODO sra文件转换为fastq文件
#' @param input_sra 输入sra文件路径，或者是 SRA ID
#' @param outdir 输出目录
#' @param threads 并行线程数
#' @param not_run 是否运行建立的run_cmd；如果FALSE，则返回建立的run_cmd字符型向量
#' @returnType 
#' @return 
#' @author ZGX
#
parallel_fastq_dump <- function(input_sra=NULL, outdir=NULL, threads=16, not_run=FALSE){
  # 建立并行fastq-dump命令
  run_cmd <- paste("parallel-fastq-dump --sra-id", input_sra, "--split-3 --gzip --threads", threads)
  run_cmd <- paste(run_cmd, "-O", outdir)
  if(not_run){
    return(run_cmd)
  }else{
    for(i in 1:length(run_cmd)){
      print(paste("Running for", i, "..."))
      print(run_cmd[i])
      system(run_cmd[i])
    }
  }
}



# #' @TODO sra文件转换为fastq文件
# #' @param input 输入路径，或者是 SRA ID
# #' @param outDir 输出目录，如果该参数为NULL，则会自动在sra文件相同目录下构建fastq目录，并将转换的fastq文件输出到该目录中
# #' @param pairEND 是否是双末端
# #' @param sratookitBase sratookit Home目录
# #' @returnType list
# #' @return 运行结果和指令
# fastqDump <- function(input=NULL, outDir=NULL, pairEND=FALSE, gzip=TRUE, sratookitBase="/pub5/xiaoyun/BioSoftware/sratoolkit-2.8.2/", proxy=FALSE, notrun=FALSE){
#   #input <- "/pub5/xiaoyun/BigData/CellLines/NTERA2/ChIP-Seq/H3K27me3/GSE31755/GSM788071/1.SRA/SRR341140.sra"
#   runCmd <- paste0(sratookitBase, "bin/fastq-dump")
#   if(pairEND)
#     runCmd <- paste(runCmd, "--split-3 --gzip")
#   runCmd <- paste(runCmd, input)
#   if(is.null(outDir)){
#     outDir <- paste(dirname(input), "fastq/", sep="/")
#   }else{
#     runCmd <- paste(runCmd, paste("-O", outDir))
#   }

#   if(proxy)
#     runCmd <- paste("proxychains4", runCmd)
#   print(runCmd)
#   if(!notrun){
#     checkDir(outDir)
#     runStat <- system(runCmd)
#     # fastq-dump 对于一部分 SRR id 会启动网络下载
#     # 然而我们本地就有这个文件了，很奇怪
#     # 解决办法就是 vdb-validate >> prefetch >> fastq-dump
#     # /pub5/xiaoyun/BioSoftware/sratoolkit-2.8.2/bin/vdb-validate ./SRR1425229.sra
#     # /pub5/xiaoyun/BioSoftware/sratoolkit-2.8.2/bin/prefetch SRR1425229.sra
#     # /pub5/xiaoyun/BioSoftware/sratoolkit-2.8.2/bin/fastq-dump SRR1425229.sra fastq/
#     # [2] "/pub5/xiaoyun/BigData/Temp/LnChrom/Human/NTERA2/ChIRP-seq/SRA/GSE58641/GSM1415922/1.SRA/SRR1425230.sra"
#     # [3] "/pub5/xiaoyun/BigData/Temp/LnChrom/Human/NTERA2/ChIRP-seq/SRA/GSE58641/GSM1415922/1.SRA/SRR1425231.sra"
#     reList <- list(runStat=runStat, outDir=outDir, runCmd=runCmd)
#     return(reList)
#   }else{
#     return(runCmd)
#   }
# }





