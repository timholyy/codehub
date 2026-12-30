#' @TODO 提取网页中的表格
#' @param input_URL 输入网页链接
#' @param index
#' @param returnNode
#' @param 
#' @param 
#' @returnType
#' @return
#'
#' @author ZGX

#
#inputURL <- "http://noble.gs.washington.edu/proj/encyclopedia/interpreted/"


getHTML_Table <- function(input_URL=NULL, index=1, returnNode=FALSE){
  library(rvest)
  file <- read_html(inputURL)
  htmlNodes <- html_nodes(file, "table")
  if(returnNode){
    return(htmlNodes)
  }else{
    htmlTableList <- html_table(htmlNodes[index], fill=TRUE)
    return(htmlTableList[[1]])
  }
}


#tt <- getTableFromHTML(inputURL, index=1, returnNode=FALSE)
#tt2 <- getTableFromHTML(inputURL, index=1, returnNode=TRUE)

