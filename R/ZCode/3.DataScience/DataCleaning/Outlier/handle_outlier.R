#' @TODO 识别并处理离群值
#' @param  input  输入数据，数值型向量
#' @param  method  识别离群值的方法
#' @param  multiplier_IQR  针对 IQR 方法的参数，1.5 for normal outliers, or 3.0 for extreme outliers
#' @returnType  list
#' @return  返回数值替换后的矩阵和离群值索引
#'
#' @author  ZGX
handle_outlier <- function(input=NULL, method=c("IQR"), multiplier_IQR=1.5){
  if(method[1]=="IQR"){
    # When googling for determine outliers it shows how to determine outliers using the Inter Quartile Range (IQR). However my supervisor and other people who will have to work with the data after I perform the analysis have no "feeling" for this method. They are used to work with standard deviation and have a "feeling" for it.
    # I am wondering whether we should calculate the boundaries using a multiplier of the standard deviation or use the inter quartile range. I will need to be able to justify my choice.
    # The usual way to determine outliers is calculating an upper and lower fence with the Inter Quartile Range (IQR). This is done as following:
    # First Quartile = Q1
    # Third Quartile = Q3
    # IQR = Q3 - Q1
    #
    # Multiplier:
    #   This is usually a factor of .
    # The multiplier would be determined by trial and error.
    #
    # Lower fence = Q1 - (IQR * multiplier)
    # Upper fence = Q3 + (IQR * multiplier)
    print("Identify outliers using IQR ...")
    q13 <- quantile(input, probs=c(0.25, 0.75))
    # iqr <- q13[2]-q13[1]
    iqr <- IQR(input)
    lowerFence <- q13[1]-iqr*multiplier_IQR
    upperFence <- q13[2]+iqr*multiplier_IQR
    print("The 1/4 and 3/4 quantiles are:")
    print(q13)
    print("The lower and upper fences are:")
    print(c(lowerFence, upperFence))
    lowerIdx <- which(input<lowerFence)
    upperIdx <- which(input>upperFence)
    res <- input
    res[upperIdx] <- upperFence
    res[lowerIdx] <- lowerFence
    return(list(res=res, lowerIdx=lowerIdx, upperIdx=upperIdx))
  }
}
 