#' @TODO 提取网页中的文件名
#' @param input_URL
#' @param type
#' @param 
#' @param 
#' @param 
#' @returnType
#' @return
#'
#' @author ZGX

#inputURL <- "http://noble.gs.washington.edu/proj/encyclopedia/interpreted/"


getHTML_FileName <- function(input_URL=NULL, type=c("http", "ftp", "withDesc")){
  library(RCurl)
  if(type=="ftp"){
    # 没测试
    filenames <- getURL(input_URL, ftp.use.epsv = FALSE, dirlistonly = TRUE)
    # Deal with newlines as \n or \r\n. (BDR)
    # Or alternatively, instruct libcurl to change \n’s to \r\n’s for us with crlf = TRUE
    # filenames = getURL(url, ftp.use.epsv = FALSE, ftplistonly = TRUE, crlf = TRUE)
    #filenames <- paste(url, strsplit(filenames, "\r*\n")[[1]], sep = "")
  }
  if(type=="http"){
    filenames <- getURL(input_URL, ftp.use.epsv = FALSE, dirlistonly = TRUE)

  }


  return(filenames)
}


