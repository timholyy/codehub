#' @TODO 读取指定的所有文件
#' @param input_files 需要读入的文件
#' @returnType list
#' @return 包含所有读入数据的list，names为文件名
#'
#' @author ZGX
readAllTables <- function(input_files=NULL, sep="\t", stringsAsFactors=FALSE, header=FALSE, skip=0, quote="", comment.char="#", check.names=FALSE, fill=FALSE, csv=FALSE){
  tableList <- list()
  for(i in 1:length(input_files)){
    # 有的时候输入的文件可能一行都没有，这种时候就会报错，因此利用 try-catch
    # 如果能够读入，则返回读入的数据，否则返回 NA，并打印错误原因
    resTable <- tryCatch({
      if(csv){
        read.csv(input_files[i], sep=sep, stringsAsFactors=stringsAsFactors, header=header, skip=skip, quote=quote, comment.char=comment.char, check.names=check.names, fill=fill)
      }else{
        read.table(input_files[i], sep=sep, stringsAsFactors=stringsAsFactors, header=header, skip=skip, quote=quote, comment.char=comment.char, check.names=check.names, fill=fill)
      }
    },
    error=function(cond) {
      print(message(cond))
      return(NA)
    })
    tableList[[i]] <- resTable
  }
  names(tableList) <- basename(input_files)
  return(tableList)
}

# 读取大数据可以考虑
# library(data.table)
# TestDT <- fread("test.txt", sep = "\t",header = FALSE, na.strings = "NA") 