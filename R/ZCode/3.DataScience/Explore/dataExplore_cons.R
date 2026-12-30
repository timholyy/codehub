#' @TODO 探索数值型特征的数据分布
#' @param  input  输入矩阵
# > head(input)
#      PID group Death_with_irAE SDF1_alpha    IL27 IL1_beta    IP10      IL7
# 1 irAE_1  irAE               N   3.185867 2.405992  1.925999 1.765535 0.3785116
# 2 irAE_2  irAE               N   3.185867 3.954196  2.292782 3.584963 1.0000000
# 3 irAE_3  irAE               N   5.259272 2.405992  1.925999 2.584963 0.4854268
# 4 irAE_4  irAE               N   3.185867 3.608809  1.632268 3.137504 0.8479969
# 5 irAE_5  irAE               Y   3.185867 2.263034  1.263034 2.807355 0.4854268
# 6 irAE_6  irAE               N   5.776104 2.405992  2.378512 3.632268 0.3785116
#' @param  outprefix  输出结果前缀，根据情况输出如下结果
# paste0(outprefix, "_density.pdf")
# paste0(outprefix, "_density.", group_col, ".pdf")
# paste0(outprefix, "_boxplot.", group_col, ".pdf")
#' @param  feat_cols  需要计算的特征
#' @param  group_col  是否根据group_col分割进行特征数据分布的展示，并计算差异
#' @param  nrow  输出的结果图片分几行展示
#' @param  test_method  检验方法，与group_col参数相关
#' @returnType  data.frame
#' @return  返回统计学检验的结果
# > head(diff_res)
#          .y. group1   group2           p  p.adj p.format p.signif   method
# 1 SDF_1alpha   irAE non_irAE 0.013224115 0.0130    0.013        * Wilcoxon
# 2      IL_27   irAE non_irAE 0.313121977 0.3100     0.31       ns Wilcoxon
# 3  IL_1_beta   irAE non_irAE 0.040598175 0.0410    0.041        * Wilcoxon
# 4      IP_10   irAE non_irAE 0.005019225 0.0050    0.005       ** Wilcoxon
# 5       IL_7   irAE non_irAE 0.001096559 0.0011   0.0011       ** Wilcoxon
# 6    Eotaxin   irAE non_irAE 0.009127211 0.0091   0.0091       ** Wilcoxon
#' @author  ZGX
# 
dataExplore_cons <- function(input=NULL, outprefix=NULL, feat_cols=NULL, group_col=NULL, nrow=2, test_method="wilcox.test"){
  # 基于密度图展示特征分布
  density_ggobj_list <- list()
  for(feat in feat_cols){
    inputdata_tmp <- input[, c(feat, group_col)]
    density_ggobj_list[[feat]] <- densityPlot_ggplot(inputData=inputdata_tmp, outfile=NULL, x_col=feat, add=c("mean", "median"), group_col=group_col, rug=FALSE, width=4, height=4)
  }
  ncol_tmp <- ceiling(length(feat_cols)/nrow)
  if(is.null(group_col)){
    outfile_tmp <- paste0(outprefix, "_density.pdf")
    mult_res <- multiplot_ggarrange(ggobj_list=density_ggobj_list, outfile=outfile_tmp, labels="AUTO", ncol=ncol_tmp, nrow=nrow, 
      legend="bottom", common.legend=TRUE, width=ncol_tmp*4, height=4*nrow)
  }else{
    outfile_tmp <- paste0(outprefix, "_density.", group_col, ".pdf")
    mult_res <- multiplot_ggarrange(ggobj_list=density_ggobj_list, outfile=outfile_tmp, labels="AUTO", ncol=ncol_tmp, nrow=nrow, 
      legend="bottom", common.legend=TRUE, width=ncol_tmp*4, height=4*nrow)
    # 基于boxplot展示特征分布
    outfile_tmp <- paste0(outprefix, "_boxplot.", group_col, ".pdf")
    diff_res <- boxplot_ggplot2_ggarrange(input=input, outfile=outfile_tmp, features=feat_cols, pval_group=group_col, paired = FALSE, test_method=test_method,
        label="p.signif", plot_add="jitter", col_palette="lancet", ncol=ncol_tmp, nrow=nrow, width=ncol_tmp*4, height=4*nrow, type_child="boxplot")
    return(diff_res)
  }
  
}
