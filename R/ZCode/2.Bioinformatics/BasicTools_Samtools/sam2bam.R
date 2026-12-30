#' @TODO 使用samtools进行sam-bam文件转换
#' @param sam_file 输入sam文件路径
#' @param rm_bam_file 是否删除未排序的bam文件
#' @param samtools_home 可执行文件目录
#' @returnType 
#' @return 转换的bam文件，排序的bam文件以及对应的bam.bai索引
#' @author ZGX
# 
sam2bam <- function(sam_file=NULL, rm_bam_file=TRUE, threads=24, not_run=FALSE, samtools_path="/lustre/inspur/bin/samtools"){
	# 设定samtools固有路径
	# samtools_path <- paste0(samtools_home, "samtools")s
	bam_file <- gsub("\\.sam$", ".bam", sam_file)
	sorted_bam_file <- gsub("\\.sam$", ".sorted.bam", sam_file)
	# 转换sam为bam文件
	run_cmd_convert <- paste(samtools_path, "view -bS -@", threads, sam_file, "-o", bam_file)
	# Import SAM to BAM when @SQ lines are present in the header:
	# samtools view -bS aln.sam > aln.bam
	# If @SQ lines are absent:
	# samtools faidx ref.fa
	# samtools view -bt ref.fa.fai aln.sam > aln.bam
	# where ref.fa.fai is generated automatically by the faidx command. 
	# http://www.htslib.org/doc/samtools-view.html
	# 排序 bam 文件
	run_cmd_sort <- paste(samtools_path, "sort -@", threads, bam_file, "-o", sorted_bam_file)
	# -m, Approximately the maximum required memory per thread, specified either in bytes or with a K, M, or G suffix. [768 MiB]
	# -m 7000000000
	# 建立bam.bai索引
	run_cmd_index <- paste(samtools_path, "index -@", threads, sorted_bam_file)
  if(not_run){
    cmd_res <- c(run_cmd_convert, run_cmd_sort, run_cmd_index)
    return(cmd_res)
  }else{
    print(run_cmd_convert)
    system(command=run_cmd_convert)
    print(run_cmd_sort)
    system(command=run_cmd_sort)
    print(run_cmd_index)
    system(command=run_cmd_index)
    # 是否删除未排序的bam文件
    if(rm_bam_file){
      print("Remove original files...")
      file.remove(bam_file)
    }
  }
}