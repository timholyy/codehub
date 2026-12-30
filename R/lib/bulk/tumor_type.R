#' @TODO 根据输入的癌症字符串，返回使用的肿瘤样本类型
#' @title ### 根据输入的癌症字符串，返回使用的肿瘤样本类型
#' @param cancer 字符串，癌症简写，例如"STAD"
#' @examples
#' @author *CY*
#'
tumor_type <- function(cancer = NULL) {
    if (cancer == "LAML") {
        type <- "03A"
    } else if (cancer == "SKCM") {
        type <- c("01A", "06A")
    } else {
        type <- "01A"
    }
    return(type)
}