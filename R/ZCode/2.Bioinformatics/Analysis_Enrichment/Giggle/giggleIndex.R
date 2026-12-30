#' @TODO 区间富集Giggle index构建函数，构建特定区间集合的Giggle index (详见总结区间富集方法)
#'
#' 参考文献：https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3042176/
#' https://github.com/ryanlayer/giggle
#'
#' @param inputFiles 输入的区间文件路径，可以使用linux通配符，例如 "roadmap_sort/*gz"
#' @param outDir 输出文件目录，注意不能和inputFiles在同一目录
#' @param sorted 是否输入的文件是排序过的
#' @returnType list
#' @return
#' runCmd: 运行指令
#' runStat: 是否成功运行，0为成功，其余为出错
#'
#' @author sda
#
giggleIndex <- function(inputFiles=NULL, outDir=NULL, sorted=FALSE, giggle_home="/sda/BioSoftware/giggle"){
  # inputFiles <- "roadmap_sort/*gz"
  # outDir <- "roadmapIndex"
  giggle_path <- paste0(giggle_home, "/bin/giggle")
  # giggle, v0.6.3
  # usage:   giggle index -i <input files> -o <output dir> -f
  #        options:
  #            -s  Files are sorted
  #            -i  Files to index (e.g. data/*.gz)
  #            -o  Index output directory
  #            -f  For reindex if output directory exists
  if(is.null(outDir)){
    outDir <- paste0(dirname(inputFiles), "_index/")
    checkDir(outDir)
  }
  runCmd <- paste0(giggle_path, " index -i '", inputFiles, "' -o ", outDir, " -f")
  if(sorted)
    runCmd <- paste(runCmd, "-s")
  runStat <- system(runCmd)
  reList <- list(runStat=runStat, runCmd=runCmd)
  return(reList)
}

# # NOTE, if the following command gives "Too many open files" try:
# # ulimit -Sn 16384
# $GIGGLE_ROOT/bin/giggle index -s -f \
#     -i "roadmap_sort/*gz" \
#     -o roadmap_sort_b
