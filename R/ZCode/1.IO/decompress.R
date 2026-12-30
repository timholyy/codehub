#' @TODO 解压输入的文件
#' @param gz.files 需要解压的文件
#' @param type 需要解压的文件格式
#' @returnType
#' @return 在gz.files所在目录中输出解压后的文件
#'
#' @author ZGX
decompress <- function(input_files, type="gz"){
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  # 解压 *.gz
  if(type=="gz"){
    for(i in 1:length(input_files)){
     print(paste("gzip -d", input_files[i], sep=" "))
     setwd(dirname(input_files[i]))
     system(command=paste("gzip -d", input_files[i], sep=" "))
    }
  }
}
