#' @TODO 一维聚类（寻找cutoff）
#' @param  input, 数值向量
#' @param  group_num, 分组数
#' @param  method, 分组方法
# 	quantile, 基于分位数方法
# 	fisher (Fisher-Jenks algorithm), This style should always be preferred to "jenks" as it uses the original
#	Fortran code and runs nested for-loops much faster.
#' @param  quantile_prob, 当method="quantile"，时有效。基于百分位数分割，例如quantile_prob=0.5时，实际上就是中值
#' @returnType numeric
#' @return c(min, cutpoint, max)
#
#' @author ZGX
#
classify_1D <- function(input=NULL, group_num=2, method=c("quantile", "fisher", "jenks"), quantile_prob=0.5){
    class_breaks <- NA
    if(method!="quantile"){
        library(classInt)
        class_breaks <- classIntervals(input, n=group_num, style=method)$brks
        # bool_idx <- sapply(class_breaks, function(x, input_vector=input){input_vector<x})
        # group_end <- 1:dim(bool_idx)[2]
        # group_start <- group_end-1
    }else{
        input_range <- range(input)
        cutpoint_value <- quantile(input, probs=quantile_prob)
        class_breaks <- c(input_range[1], cutpoint_value, input_range[2])
    }
    return(class_breaks)
}
# library(BAMMtools)



# # Set up example data
# my_n <- 100
# set.seed(1)
# x <- mapply(rnorm, n = my_n, mean = (1:5) * 5)

# The speed up is huge, i.e.
# getJenksBreaks(x, 6)

# > microbenchmark( getJenksBreaks(x, 6, subset = NULL),  classIntervals(x, n = 5, style = "jenks"), unit="s", times=10)
# Unit: seconds
#                                       expr         min          lq        mean      median          uq         max neval cld
#        getJenksBreaks(x, 6, subset = NULL) 0.002824861 0.003038748 0.003270575 0.003145692 0.003464058 0.004263771    10  a 
#  classIntervals(x, n = 5, style = "jenks") 2.008109622 2.033353970 2.094278189 2.103680325 2.111840853 2.231148846    10   

# From ?BAMMtools::getJenksBreaks
# The Jenks natural breaks method was ported to C from code found in the classInt R package.
# The two programs are the same; one is faster than the other because of their implementation (C vs R).
