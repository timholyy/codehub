#' @TODO 利用ggplot输出boxplot
#' @param  inputData_ggplot 输入矩阵
# > head(data_merged_ggplot)
#          Sample   Group variable     value
# 1  T12-034-1-D5     Bad      AST  4.807355
# 2   T12-219-I15     Bad       PA  7.199672
# 3  T12-034-1-H3     Bad      ALT  6.392317
# 4  T12-034-1-D7     Bad     DBil  2.584963
# 5    T12-219-H5    Good      A/G  1.070389
# 6 T12-034-1-B15    Good       PA  7.693487
# 7 T12-034-2-D15    Good     TBil  4.632268
# 8 T12-034-2-C11    Good       PA  7.228819
# 9  T12-034-1-B5     Bad     DBil  2.906891
#' @param  outfile 输出文件路径，需要给出扩展名，例如 test.pdf
#' @param  x 使用哪一列作为x坐标轴
#' @param  y 使用哪一列作为y坐标轴
#' @param  color 使用哪一列作为颜色列（同时也是分组列）
#' @param  pval_group 基于哪一列作为分组依据，进行统计学检验
#' @param  test_method 进行统计学检验的方法
#' @param  paired 是否配对检验
#' @param  label 统计学检验在图上的输出模式
    # label="p.signif" 输出 *, ***, ns
    # label=NULL 输出 Wilcoxon, p=0.005
#' @param  title 标题
#' @param  plot_add 在boxplot上添加什么元素。jitter添加散点，none不添加
#' @param  col_palette 颜色模板
#' @param  force_plot 是否不论pvalue如何，强行输出boxplot
#' @param  width 输出pdf的宽
#' @param  height 输出pdf的高
#' @returnType
#' @return
#'
#' @author ZGX
#
violin_ggplot2 <- function(inputData_ggplot=NULL, outfile=NULL, x=NULL, y=NULL, color=NULL, 
    pval_group=NULL, test_method=c("wilcox.test", "kruskal.test"), paired=FALSE, label="p.signif",
    title=NULL, plot_add=c("boxplot", "median_iqr"), col_palette=c("lancet", "npg", "aaas", "jco"),
    force_plot=FALSE, width=7, height=7, base_size=11){
    library(ggpubr)
    resArr <- NA
    ggobj <- ggviolin(data=inputData_ggplot, x=x, y=y, color=NA, fill=color, palette=col_palette[1], add=plot_add[1], title=title, size=0.1,
        add.params=list(color = "black", fill="white", width=0.1, size=0.3))
    # 是否针对pval_group进行统计学检验
    if(!is.null(pval_group)){
        group_names <- unique(as.character(inputData_ggplot[, pval_group]))
        compare_cols_arr <- combn(group_names, 2)
        compare_cols_list <- as.list(as.data.frame(compare_cols_arr, stringsAsFactors=FALSE))
        ggobj <- ggobj + stat_compare_means(data=inputData_ggplot, aes_string(group=pval_group), comparisons=compare_cols_list, paired = paired, label=label, method=test_method[1])
        compare_formula <- as.formula(paste(y, "~", pval_group))
        compare_means_res <- compare_means(formula=compare_formula, data=inputData_ggplot, method=test_method[1], paired = paired)
        resArr <- as.data.frame(compare_means_res, check.names=FALSE)
    }
    # 设定主题
    ggobj <- ggobj + theme_light(base_size = base_size)
    # 输出文件
    if(!is.null(outfile) && (force_plot || any(resArr$p<0.05))){
        checkDir(dirname(outfile))
        ggsave(filename=outfile, plot=ggobj, width=width, height=height, device="pdf")
    }
    return(list(resArr=resArr, ggobj=ggobj))
}