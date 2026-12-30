#' @TODO 计算read counts
#' @param  input_bams bam文件路径
#' @param  outfile 输出的read count matrix文件路径
#' @param  anno_path 基因注释文件路径
#' @param  threads 调用线程数
#' @param  not_run 是否在R环境中直接运行
#' @param  count_method 计算read counts的方法
#' @returnType 
#' @return
#' @author ZGX
#

read_count <- function(input_bams=NULL, outfile="merged_read_counts.txt", anno_path=NULL, paired=FALSE, threads=64, not_run=FALSE, count_method="featureCounts"){
  # 确保输出目录存在
  checkDir(dirname(outfile))
  # input_bams <- paste0(input_bam_dir, "*.bam")
  if(paired){
    count_method <- paste(count_method, "-p")
  }
  run_cmd <- paste(count_method, "-T", threads, "-a", anno_path, "-o", outfile, "-t exon -g gene_name", paste(input_bams, collapse=" "))
  # run_cmd <- paste(run_cmd, )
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

