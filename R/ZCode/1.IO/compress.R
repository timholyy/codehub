#' @TODO 压缩给定目录的所有文件
#' @param input_dir 目标目录
#' @param output 输出的压缩文件名
#' @param exclude 需要排除的文件名，注意只是文件名，不要写绝对路径
#' @returnType
#' @return 在input_dir目录中输出压缩后的文件
#'
#' @author ZGX
#
compress <- function(input_dir=NULL, output="output.zip", exclude=NULL){
	old_wd <- getwd()
	on.exit(setwd(old_wd), add = TRUE)
	setwd(input_dir)
  comFiles <- list.files(".")
	if(!is.null(exclude))
		comFiles <- setdiff(comFiles, exclude)
	zipRes <- zip(output, comFiles)
	# 如错压缩没有错误的话，返回 0
	return(zipRes)
}