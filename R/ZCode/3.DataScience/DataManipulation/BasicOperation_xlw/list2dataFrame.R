# Date:  Mon Nov 05 08:19:00 2018 ------------------------------
# Function: list2dataFrame
# list中的每个元素都包含相同的元素，将数据格式转换为data.frame
# 
###################################################################
#' @@ list2dataFrame
#' @param  specific_list 一个特殊的list, 每个元素包含的内容是一样的
#' @returnType 
#' @return 
#' 
#' @author 
list2dataFrame <- function(specific_list)
  {
  check_names <- sapply(specific_list, names)
  if(identical(check_names[,1], check_names[,2])){
    target_dataFrame <- sapply(specific_list, function(step){unlist(step)})
    return(target_dataFrame)
  }
}