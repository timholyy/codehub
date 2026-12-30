#' @TODO 检查给定目录是否存在，并确保可写
#' @param inpurDirs 需要检查的目录
#' @returnType 逻辑值向量
#' @return 返回 TRUE/FALSE
#'
#' @author ZGX
checkDir <- function(inpurDirs){
  # 构建内部调用函数
  #' @TODO 检查给定目录是否存在，并确保可写，这个只处理一个目录
  checkDir_core <- function(inpurDir){
    if(dir.exists(inpurDir)){
      # 设置可写
      #writable <- file.access(inpurDir, mode=2)
      # 0 test for existence.
      # 1 test for execute permission.
      # 2 test for write permission.
      # 4 test for read permission.
      Sys.chmod(inpurDir, mode="775", use_umask = FALSE)
    }else{
      dir.create(inpurDir, showWarnings = TRUE, recursive=TRUE, mode="775")
      Sys.chmod(inpurDir, mode="775", use_umask = FALSE)
    }
  }
  # 对输入的目录进行批量处理
  sapply(inpurDirs, checkDir_core)
}
