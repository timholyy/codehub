#' @TODO 基于突变的0-1矩阵，构建系统发生树
#' @param input 输入突变矩阵，行为突变列为样本
# > head(input)
#           sample1 sample2 sample3 sample4 sample5
# mutation1       1       0       0       0       0
# mutation2       0       1       1       0       1
# mutation3       0       0       1       0       0
# mutation4       1       1       1       0       1
# mutation5       0       1       0       0       0
# mutation6       0       1       0       1       1
#' @param method 替换方法
#' @returnType phylo class
#' @return 返回系统发生树
#'
#' @author ZGX
#
get_Phylo_Tree_bin <- function(input=NULL, outfile=NULL, width=7, height=7){
  library(phangorn)
  data_phyDat <- phyDat(data=input, type="USER", levels=c("1", "0"))
  dist_sample <- dist.hamming(x=data_phyDat, ratio = TRUE, exclude = "none")
  tree_NJ <- NJ(x=dist_sample)
  treeRatchet <- pratchet(data=data_phyDat, start=tree_NJ, method = "fitch", maxit = 1000,
    minit = 10, k = 10, trace = 1, all = FALSE, rearrangements = "SPR", perturbation = "ratchet")
  treeRatchet2 <- acctran(tree=treeRatchet, data=data_phyDat)
  if(!is.null(outfile)){
    checkDir(dirname(outfile))
    pdf(outfile, width=width, height=height)
    plot(treeRatchet2, type = "unrooted")
    dev.off()
  }
  return(treeRatchet2)
}



