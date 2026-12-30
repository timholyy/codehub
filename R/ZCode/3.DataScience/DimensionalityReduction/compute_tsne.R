#' @TODO 根据基因表达谱，计算tsne坐标
#' @param  exp_file ：字符，表达谱名字
#' @param
#' @param
#' @returnType 字符 matrix
#' @return exp_file表达谱的 tsne 分析结果，包含2列，分别为 dim1 和 dim2
#'
#' @author  ZGX



compute_tsne <- function(exp_file)
{
  library(Rtsne)
    ## 根据细胞数目的多少设置复杂度
    cellCount <- ncol(exp_file)
    if(cellCount <= 30){ perplexity <- 5 }  ## (0,30]
    if((cellCount >30) & (cellCount <= 50)){ perplexity <- 10 } ## (30,50]
    if((cellCount > 50) & (cellCount <= 60)){ perplexity <- 15 } ## (50,60]
    if((cellCount >  60) & (cellCount <= 80)){ perplexity <- 20 } ## (60,80]
    if((cellCount >  80) & (cellCount <= 90)){ perplexity <- 25 } ## (80,90]
    if( cellCount > 90){ perplexity <- 30 } ## (90,]
    ## tsne 计算坐标
    set.seed(1234)
    tsne <- Rtsne(t(exp_file), perplexity=perplexity, theta=0, max_iter=5000,check_duplicates = FALSE)
    location <-  tsne$Y[, 1:2]
    colnames(tsne_allData) <- c("Dim-1","Dim-2")
    return(tsne_allData)
}
