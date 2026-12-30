#' @TODO 利用ggplot输出密度图
#' @param  inputData 输入矩阵
# > head(inputData)
#   exp_risk_score_coefs_mean risk_class
# 1                 1.0154712        Low
# 2                 0.9275334        Mid
# 3                 0.8926196        Low
# 4                 0.7486796        Low
# 5                 1.2332175        Mid
# 6                 1.3005522        Mid
#
#' @param  outfile 输出文件路径，需要给出扩展名，例如 test.pdf
#' @param  x_col 使用哪一列作为x坐标轴
#' @param  group_col 使用哪一列作为分组依据
#' @param  add 添加代表均值或中值的直线
#' @param  rug 是否添加marginal rug
#' @param  col_palette 颜色模板
#' @returnType ggpubr object
#' @return
#'
#' @author ZGX
#
densityPlot_ggplot <- function(inputData=NULL, outfile=NULL, x_col=NULL, group_col=NULL, add=c("mean", "median"), rug=TRUE, title=NULL, col_palette="lancet", width=7, height=7){
    library(ggpubr)
    # The qplot function is supposed make the same graphs as ggplot, but with a simpler syntax. However, in practice, it’s often easier to just use ggplot because the options for qplot can be more confusing to use.
    ## Basic histogram from the vector "rating". Each bin is .5 wide.
    ## These both result in the same output:
    # qplot(dat$rating, binwidth=.5)
    # Histogram overlaid with kernel density curve
    # Histogram with density instead of count on y-axis
    # Overlay with transparent density plot
    # checkPoints <- unique(quantile(hitCounts_adjust, probs=seq(0,1,length=10)))
    # length(checkPoints)
    # 13
    # aes(y=..density..),
    # bins
    # breaks=checkPoints
    ggobj <- ggdensity(data=inputData, x=x_col, y = "..density..", add=add[1], rug=rug, title=title, color=group_col, fill=group_col, palette=col_palette)
    ggobj <- ggobj + theme_light()
    if(!is.null(outfile)){
        ggsave(filename=outfile, plot=ggobj, width=width, height=height)
    }
    return(ggobj)
}


