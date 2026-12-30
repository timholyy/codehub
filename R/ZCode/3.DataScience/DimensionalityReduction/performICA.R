

## 这些函数主要用于对单细胞表达谱进行ICA分析，包括输入数据的预处理，IC数目的确定和利用fastICA实现ICA。

#### 需要用到的R包
# library(fastICA)
# library(jackstraw)

##*********************************************************************************************************************************##



# Date:  Fri May 10 21:16:19 2019 ------------------------------
# Function: 1、该函数用于ICA的单细胞表达谱预处理
# 
# 
###################################################################
#' @@ 
#' @param  expMat     基因表达谱，行是基因，列是细胞,需要进行对数转换。
#'                    此处的expMat是进行一次ICA所对应的的表达谱。比如对单个样本基因ICA，那么expMat是单样本表达谱
#' @param  TOP_HVG    0到1之间的数值，表示取出CV处于前 TOP_HVG*100% 的基因
#' @param  HighExp    数值型，表示高表达的阈值
#' @param  cellScale  TRUE or FALSE 是否需要对细胞进行标化，默认进行标化
#' @param  base       数值型，该参数表示表达谱进行log转化的底数
#' @param  Pseudo     数值型，log 转换时假计数的值
#' @param  TPMDivided 数值型。考虑到单细胞文库的转录本数量(文库复杂度 ),
#'                    进行 "TPM/TPMDivided"处理的TPMDivided的值
#' @param  
#' 
#' @returnType 与expMat相同
#' @return  选出来的基因的表达谱
#' 
#' @author yhting



processEXP_ICA <- function(expMat, TOP_HVG=1, HighExp=4, cellScale=TRUE, base=2,Pseudo=1,TPMDivided=10)
{
  library(fastICA)
library(jackstraw)
  ## 1、计算基因的变异系数 CV=SD/MEAN
  CV <- apply(expMat,1,function(x){ sd(x)/mean(x)}) 
  CV <- na.omit(CV)
  
  ## 2、取出CV较大的基因
  sortCV <- sort(CV,decreasing=TRUE)
  gene_HighCV <- names(sortCV[1:(length(CV)*TOP_HVG)])
  
  
  ## 3、计算gene的平均表达水平 Ea = log2(mean(tpm) + 1)
  TPMExp <- (base^expMat-Pseudo)*TPMDivided
  Ea <- log2(rowMeans(TPMExp)+1)
  
  ## 4、取出高表达的基因
  gene_HighEa <- names(Ea[Ea > HighExp])
  
  ## 5、取出同时满足2个条件的基因的表达谱
  featureGene  <-  intersect(gene_HighCV,gene_HighEa)
  featureExp <- expMat[featureGene,,drop=F]
  
  ## 6、细胞标化？
  if(cellScale){scaleExp <- scale(featureExp)}else{scaleExp <- featureExp }
  
  
  return(scaleExp)    
}



##*********************************************************************************************************************************##



# Date:  Sat May 11 08:24:44 2019 ------------------------------
# Function: 1、利用 Jackstraw 计算显著主成分， 确定ICA的IC数目。
# 
# 
###################################################################

#' @@ 
#' @param  ExpICA       用于进行ICA的表达谱，行是基因，列是细胞。
#' @param  cellScale    TRUE or FALSE 是否需要对ExpICA中的细胞进行标化.
#'                      若ExpICA已经进行了标化，那么此处 cellScale=FALSE，反之cellScale=TRUE
#' @param  
#' @returnType  list           
#' @return    包含2个元素的list。第一个元素“r”表示显著主成分的数目；第二个元素“p”表示各个主成分对应的显著性P值
#' 
#' @author yhting


ICnumber <- function(ExpICA, cellScale=FALSE)
{
library(fastICA)
library(jackstraw)
  ## 1、细胞标化
  if(cellScale){scaleExp <- scale(ExpICA)}else{scaleExp <- ExpICA }
  
  ## 2、对基因进行中心化(中心化后的表达谱行是基因，列是细胞) 
  geneCenterExp <- t(scale(t(scaleExp), scale = FALSE,center=TRUE))
  
  ## 3、利用 Jackstraw 计算显著主成分， 确定ICA的IC数目。（输入数据：行是基因，列是细胞）
  sigPC <- permutationPA(geneCenterExp, B = 200, threshold = 0.05, verbose = F, seed = 1234)
  
  return(sigPC)
}



##*********************************************************************************************************************************##




# Date:  Sat May 11 14:26:13 2019 ------------------------------
# Function: 2、根据上述的IC数目，利用fastICA函数进行ICA
# 
# 
###################################################################
#' @@ 
#' @param  ExpICA      用于进行ICA的表达谱，行是基因，列是细胞。
#' @param  countIC     正整数，表示ICA中IC的数目，是函数 ICnumber 的输出结果中的第一个元素“r”(sigPC$r)
#' @param  cellScale    TRUE or FALSE 是否需要对ExpICA中的细胞进行标化.
#'                      若ExpICA已经进行了标化，那么此处 cellScale=FALSE，反之cellScale=TRUE
#' @param  
#' @returnType   list
#' @return   fastICA的输出结果，是一个包含5个元素的list。
#'           X: 对输入矩阵(行是细胞，列是基因)的列进行中心化后的矩阵。
#'           K: 白化后的矩阵，行是基因，列是主成分(pre-whitening matrix that projects data onto the first n.comp principal components)
#'           W: 解混矩阵(estimated un-mixing matrix)
#'           A: 混合矩阵，也是gene-loading矩阵，行是IC，列是基因(estimated mixing matrix)
#'           S: 源矩阵，也是cell-loading矩阵，行是细胞，列是IC(estimated source matrix)
#'           
#' 
#' @author yhting

performICA <- function(ExpICA, countIC, cellScale=FALSE)
{
library(fastICA)
library(jackstraw)
  ## 1、细胞标化
  if(cellScale){scaleExp <- scale(ExpICA)}else{scaleExp <- ExpICA }
  
  ## 2、进行ICA
  ### fastICA的输入数据要求行是细胞，列是基因。
  resICA <- fastICA(t(scaleExp),
                    n.comp = countIC,
                    alg.typ = "parallel", 
                    fun = "exp",
                    alpha = 1.0, 
                    method = "C", 
                    row.norm = FALSE, 
                    maxit = 200,
                    tol = 1e-04, 
                    verbose = FALSE, 
                    w.init = NULL)
  
  return(resICA)
}




