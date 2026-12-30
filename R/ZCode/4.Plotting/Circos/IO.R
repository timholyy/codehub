# TODO: Add comment
# 
# Author: xiaoyun
###############################################################################


##########################################################
##MAIN：产生随机的目录
##DESC: 
##########################################################
#' 
#' @param time 如果需要很多的随机目录，那么需要以时间进行建立目录，否则会冲突
#' @returnType 
#' @return 
#' 
#' @author xiaoyun
#' @export
tempdir.xiao <- function(time=FALSE){
	t.dir <- tempdir();
	if(time){
		t.sub <- gsub(" ", "-", Sys.time());
	}else{
		t.sub <- paste(sample(letters, 3, replace=TRUE), sample(1:10, 3, replace=TRUE), collapse="", sep="")		
	}
	#t.dir <- paste(t.dir, t.sub, sep="/");
t.dir <- paste(t.dir, t.sub, sep="/");
	dir.create(path=t.dir)
	return(t.dir)
}

#重定向linux命令结果
#RS.eval(c, system("tophat2 2>&1", intern=TRUE))

#删除目录中的文件
#unlink("", recursive=TRUE)
