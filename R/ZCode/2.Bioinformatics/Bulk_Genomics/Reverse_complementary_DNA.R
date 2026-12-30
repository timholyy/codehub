#' @TODO 获取DNA的反向互补序列
#' @param DNA DNA序列，例如'ATTTAGCGATGCGGCTATGCTATCGGA'（可小写）
#' @param reverse 是否需要将序列反向输出
#' @returnType character
#' @return 
#' 
#' author LX

Reverse_complementary_DNA <- function(DNA = NULL, reverse = TRUE){
    #加载mgsub和stringi
    library(mgsub)
    library(stringi)
    #使用mgsub获取互补序列
    complementary_DNA=mgsub(DNA,   #原始序列
                    c("A","T","G","C","a","g","t","c","N","n"),  #原始碱基
                    c("T","A","C","G","t","c","a","g","N","n")   #互补碱基
                     )
    if(reverse == TRUE){
        #使用stri_reverse获取反向序列
        complementary_DNA=stri_reverse(complementary_DNA)
    }
    #输出
    return(complementary_DNA)
}
