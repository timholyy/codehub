#' @TODO 区间富集Giggle.....
# @Date:   2018-05-22 10:18:53
# @Last modified by:   sda


# Date:  Sun Apr  8 19:05:10 2018 ------------------------------
# Function: 获取特定区间集合的Giggle index
#
###################################################################
#'
#' 参考文献：https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3042176/
#' https://github.com/ryanlayer/giggle
#'
#' @param inputFiles 输入的区间文件路径，可以使用linux通配符，例如 "roadmap_sort/*gz"
#' @param outDir 输出文件目录
#' @param sorted 是否输入的文件是排序过的
#' @returnType list
#' @return
#' runCmd: 运行指令
#' runStat: 是否成功运行，0为成功，其余为出错
#'
#' @author sda
#
giggleQueryFile <- function(inputFiles=NULL, giggle_home="/sda/BioSoftware/giggle"){
  bgzip_path <- paste0(giggle_home, "/lib/htslib/bgzip")
  outfile <- paste0(inputFiles, ".bed.gz")
  outfile <- gsub(".bed.bed.", ".bed.", outfile)
  runCmd <- paste(bgzip_path, "-c", inputFiles, ">", outfile)
  runStat <- system(runCmd)
  reList <- list(runStat=runStat, runCmd=runCmd)
  return(reList)
}

# # NOTE, if the following command gives "Too many open files" try:
# # ulimit -Sn 16384
# $GIGGLE_ROOT/bin/giggle index -s -f \
#     -i "roadmap_sort/*gz" \
#     -o roadmap_sort_b
