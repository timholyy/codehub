#' @TODO 区间富集Giggle核心函数(速度远快于GAT)，基于Giggle index对输入区间进行区间富集的显著性检验 (详见总结区间富集方法)
#'
#' 参考文献：https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3042176/
#' https://github.com/ryanlayer/giggle
#'
#' @param queryFile 查询区间文件，BED3格式
#' @param indexFiles 输入的Giggle Index文件路径，可以使用linux通配符，例如 "roadmap_sort/*gz"
#' @param output 输出文件路径，输出的是gz文件
#' @returnType list
#' @return
#' runCmd: 运行指令
#' runStat: 是否成功运行，0为成功，其余为出错
#'
#' @author sda
#' NOTE: Index files and query files MUST be bgzipped
#
giggleSearch <- function(queryFile=NULL, indexFiles=NULL, output=NULL, giggle_home="/sda/BioSoftware/giggle"){
  # NOTE: Index files and query files MUST be bgzipped
  giggle_path <- paste0(giggle_home, "/bin/giggle")
  # giggle, v0.6.3
  # usage:   giggle search -i <index directory> [options]
  #      options:
  #          -i giggle index directory
  #          -r <regions (CSV)>
  #          -q <query file>
  #          -o give results per record in the query file (omits empty results)
  #          -c give counts by indexed file
  #          -s give significance by indexed file (requires query file)
  #          -v give full record results
  #          -f print results for files that match a pattern (regex CSV)
  #          -g genome size for significance testing (default 3095677412)
  #          -l list the files in the index
  runCmd <- paste0(giggle_path, " search -s -i '", indexFiles, "' -q ", queryFile, " > ", output)
  runStat <- system(runCmd)
  # 读取结果文件
  if(file.exists(output)){
    reArr <- read.table(output, sep="\t", header=FALSE, stringsAsFactors=FALSE)
    reArr[,1] <- gsub(".bed.gz", "", basename(as.character(reArr[,1])))
    colnames(reArr) <- c("input", "totalNum", "overlapNum", "oddsRatio", "fishers_two_tail", "fishers_left_tail", "fishers_rigth_tail", "combo_score")
    # 返回结果
    reList <- list(reArr=reArr, runStat=runStat, runCmd=runCmd)
    return(reList)
  }else{
    # 返回结果
    reList <- list(runStat=runStat, runCmd=runCmd)
    return(reList)
  }
}

# # List files in the index
# $GIGGLE_ROOT/bin/giggle search -l \
#     -i roadmap_sort_b/
#
# # Search
# $GIGGLE_ROOT/bin/giggle search -s \
#     -i roadmap_sort_b/ \
#     -q GSM1218850_MB135DMMD.peak.q100.bed.gz \
# > GSM1218850_MB135DMMD.peak.q100.bed.gz.result
