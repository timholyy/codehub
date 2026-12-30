#' @TODO 利用ggplot输出boxplot
#' @param  input 输入矩阵
# > head(input[, 1:7])
#        barcode  TI_CD8Sig group_CD8           B  CD4_Memory   CD4_Naive
# 1 TCGA.3M.AB46  1.0364787      High -0.40508225 -0.49862554  0.45098985
# 2 TCGA.3M.AB47  0.5826653      High  0.38860425  0.05378131 -0.11058255
# 3 TCGA.B7.5818 -0.7386169       Low -0.05651705  0.06344468 -0.05013081
# 4 TCGA.B7.A5TI  0.5431796      High  0.17858684 -0.31516103  0.18259142
# 5 TCGA.B7.A5TJ  1.0120085      High -0.27713106 -0.19548136  0.26683623
# 6 TCGA.B7.A5TK -2.8548653       Low  0.28991178  0.48272877  0.13445872
#' @param  outfile 输出文件路径，需要给出扩展名，例如 test.pdf
#' @param  features 利用boxplot比较哪些列，字符型向量，例如 c("CD4_Memory", "CD4_Naive")
#' @param  pval_group 基于哪一列作为分组依据，进行统计学检验
#' @param  paired 是否配对检验
#' @param  label 统计学检验在图上的输出模式
# label="p.signif" 输出 *, ***, ns
# label=NULL 输出 Wilcoxon, p=0.005
#' @param  plot_add 在boxplot上添加什么元素。jitter添加散点，none不添加
#' @param  col_palette 颜色模板
#' @param  nrow 输出pdf组图的行数
#' @param  ncol 输出pdf组图的列数
#' @param  width 输出pdf组图的宽
#' @param  height 输出pdf组图的高
#' @param  width_child 组图中，每一张图的宽
#' @param  height_child 组图中，每一张图的高
#' @returnType data.frame
#' @return 特征的wilcox检验结果
# > resArr
#      .y. group1 group2          p p.adj p.format p.signif   method
# 1   EGFR     NR      R 0.19471837 0.190     0.19       ns Wilcoxon
# 2   RAC1     NR      R 0.58553095 0.590     0.59       ns Wilcoxon
# 3    ALK     NR      R 0.09726951 0.097    0.097       ns Wilcoxon
# 4  FGFR1     NR      R 0.22730131 0.230     0.23       ns Wilcoxon
# 5   FLT3     NR      R 0.09726951 0.097    0.097       ns Wilcoxon
#
#' @author ZGX
#
boxplot_ggplot2_ggarrange <- function(input=NULL, outfile=NULL, features=NULL, pval_group=NULL, paired = FALSE, test_method="kruskal.test",
    label="p.signif", plot_add="jitter", col_palette="lancet", ncol=1, nrow=1, width=7, height=7, width_child=4, height_child=4, type_child="boxplot"){
    # 对每一个特征进行计算
    diff_list_tmp <- list()
    for(feat_name in features){
        if(type_child=="boxplot"){
            diff_list_tmp[[feat_name]] <- boxplot_ggplot2(inputData_ggplot=input, outfile=NULL, x=pval_group, y=feat_name, color=pval_group, 
                pval_group=pval_group, paired=paired, test_method=test_method, title=feat_name, label=label, plot_add=plot_add, col_palette=col_palette, width=width_child, height=height_child)
        }
        if(type_child=="violin_plot"){
            diff_list_tmp[[feat_name]] <- violin_ggplot2(inputData_ggplot=input, outfile=NULL, x=pval_group, y=feat_name, color=pval_group, 
                pval_group=pval_group, test_method=test_method, title=feat_name, label=label, plot_add=plot_add, col_palette=col_palette, width=width_child, height=height_child)
        }
    }
    # 返回结果矩阵
    resArr <- Reduce("rbind", lapply(diff_list_tmp, function(x){x$resArr}))
    # 输出图片
    ggobj_list <- lapply(diff_list_tmp, function(x){x$ggobj})
    # 拼接四个图于同一个pdf页面
    multiplot_ggarrange(ggobj_list=ggobj_list, outfile=outfile, labels="AUTO", ncol=ncol, nrow=nrow, legend="bottom", common.legend=TRUE, width=width, height=height)
    return(resArr)
}


