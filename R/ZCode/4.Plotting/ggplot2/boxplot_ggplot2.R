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
    # list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1),
    # symbols = c("****", "***", "**", "*", "ns"))’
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
boxplot_ggplot2 <- function(inputData_ggplot=NULL, outfile=NULL, x=NULL, y=NULL, color=NULL, 
    pval_group=NULL, test_method=c("wilcox.test", "t.test"), paired = FALSE, label="p.signif",
    title=NULL, plot_add=c("jitter", "none"), col_palette=c("lancet", "npg", "aaas", "jco"), 
    force_plot=FALSE, width=7, height=7, base_size=11){
    library(ggpubr)
    resArr <- NA
    ggobj <- ggboxplot(data=inputData_ggplot, x=x, y=y, color=color, palette=col_palette[1], add=plot_add[1], title=title)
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





#     boxplot_res <- boxplot_ggplot2_ggarrange(inputData_ggplot=data_merge, outfile=outfile_tmp, features=var2_cols, pval_group="risk", 
#         paired = FALSE, label="p.signif", plot_add="boxplot", col_palette="lancet", ncol=ncol_tmp, nrow=nrow_tmp, width=4*ncol_tmp, height=4*nrow_tmp, 
#         width_child=4, height_child=4, type_child="violin_plot")
# # median_iqr








# #' @TODO 利用ggplot输出boxplot
# #' @param  inputData_ggplot 输入矩阵
# # > head(data_merged_ggplot)
# #          Sample   Group variable     value
# # 1  T12-034-1-D5     Bad      AST  4.807355
# # 2   T12-219-I15     Bad       PA  7.199672
# # 3  T12-034-1-H3     Bad      ALT  6.392317
# # 4  T12-034-1-D7     Bad     DBil  2.584963
# # 5    T12-219-H5    Good      A/G  1.070389
# # 6 T12-034-1-B15    Good       PA  7.693487
# # 7 T12-034-2-D15    Good     TBil  4.632268
# # 8 T12-034-2-C11    Good       PA  7.228819
# # 9  T12-034-1-B5     Bad     DBil  2.906891
# #' @param  outfile 输出文件路径，需要给出扩展名，例如 test.pdf
# #' @param  x 使用哪一列作为x坐标轴
# #' @param  y 使用哪一列作为y坐标轴
# #' @param  group 使用哪一列作为分组依据
# #' @param  facet.by 使用哪一列作为分组依据，注意，这个是基于是facet的，设置这个参数后，就会基于facet.by列构建分组面板，然后再设置x即可，保持group=NULL
# #' @param  pval_group 基于哪一列作为分组依据，进行统计学检验
# #' @param  force_plot 是否不论pvalue如何，强行输出boxplot
# #' @param  recolnames 是否重命名列名，注意该功能目前只适用于两组比较的情况
# #' @param  compare_cols_list 指定特定x轴特定坐标组进行进行统计学检验
# # 例如，x轴的坐标为c("dose_0.5", "dose_1", "dose_2")
# # 希望每一组都和dose_0.5比较，因此，设定compare_cols_list=list(c("dose_0.5", "dose_1"), c("dose_0.5", "dose_2"))
# #' @param  label 统计学检验在图上的输出模式
# # label="p.signif" 输出 *, ***, ns
# # label=NULL 输出 Wilcoxon, p=0.005
# #' @param  plot_add 在boxplot上添加什么元素。jitter添加散点，none不添加
# #' @param  col_palette 颜色模板
# #' @param  ylim y轴取值范围
# #' @param  fontsize 字体大小
# #' @param  rotate_x_axis 逆时针旋转x轴的角度。设为NULL，不旋转
# # 注意，fontsize和rotate_x_axis参数暂时废弃
# #' @param  width 输出pdf的宽
# #' @param  height 输出pdf的高
# #' @returnType
# #' @return
# #'
# #' @author ZGX
# boxplot_ggplot <- function(inputData_ggplot=NULL, outfile=NULL, x=NULL, y=NULL, group=NULL, facet.by=NULL, pval_group=NULL, compare_cols_list=NULL, 
#   test_method=c("wilcox.test", "t.test"), label="p.signif", plot_add=c("jitter", "none"), col_palette=c("lancet", "npg", "aaas", "jco", "ucscgb", "uchicago", "simpsons", "rickandmorty"), 
#   force_plot=FALSE, rotate_x_axis=NULL, recolnames=FALSE, ylim=NULL, fontsize=16, width=7, height=7, return_ggobj=FALSE){
#   library(ggpubr)
#   # data("ToothGrowth")
#   # inputData_ggplot <- ToothGrowth
#   # dose <- paste0("dose_", inputData_ggplot[,"dose"])
#   # inputData_ggplot[,"dose"] <- dose
#   # x <- "dose"
#   # y <- "len"
#   # group <- pval_group <- "supp"
#   # if(group_na_rm)
#   #   inputData_ggplot <- inputData_ggplot[which(!is.na(inputData_ggplot[,group])),] 
#   resArr <- NA
#   ggobj <- ggboxplot(inputData_ggplot, x=x, y=y, color=group, palette=col_palette[1], facet.by=facet.by, add=plot_add[1], outlier.shape = NA)
#   # 是否针对pval_group进行统计学检验
#   if(!is.null(pval_group)){
#     # ggobj <- ggobj + stat_compare_means(aes(group=pval_group))
#     if(!is.null(facet.by)){
#       pval_group <- x
#     }
#     if(is.null(label)){
#       drawExprs <- paste0("ggobj <- ggobj + stat_compare_means(aes(group=", pval_group, "), method='", test_method[1], "')")
#     }else{
#       drawExprs <- paste0("ggobj <- ggobj + stat_compare_means(aes(group=", pval_group, "), method='", test_method[1], "', label='", label, "')")
#     }
#     # 需要用表达式做。。。
#     eval(parse(text=drawExprs))
#     if(!is.null(facet.by)){
#       # 统计学检验
#       eval(parse(text=paste0("resArr <- as.data.frame(compare_means(", y, " ~ ", pval_group, ", inputData_ggplot, method='", test_method[1], "', group.by='", facet.by, "'), check.names=FALSE)")))
#       # 计算各组均值
#       mean_arr_list <- split(inputData_ggplot, f=inputData_ggplot[, facet.by])
#       mean_arr_list <- lapply(mean_arr_list, function(x, mean_group=pval_group){
#         tapply(x[,"value"], x[, mean_group], FUN=mean, na.rm=TRUE)
#       })
#       if(length(mean_arr_list)>1){
#         mean_arr <- Reduce("rbind", mean_arr_list)
#         colnames(mean_arr) <- paste0("Group_", colnames(mean_arr))
#         mean_arr <- data.frame(mean_arr, variable=names(mean_arr_list))
#         rownames(mean_arr) <- NULL
#       }else{
#         mean_arr <- data.frame(names(mean_arr_list), t(as.data.frame(mean_arr_list[[1]])))
#         colnames(mean_arr) <- c("variable", paste0("Group_", names(mean_arr_list[[1]])))
#         rownames(mean_arr) <- NULL
#       }
#       resArr <- merge(resArr, mean_arr, by="variable")
#     }else{
#       eval(parse(text=paste0("resArr <- as.data.frame(compare_means(", y, " ~ ", pval_group, ", inputData_ggplot, method='", test_method[1], "', group.by='", x, "'), check.names=FALSE)")))
#     }
#   }
#   # 是否对列名进行强行重命名
#   if(recolnames){
#     # 因为有的时候group1和group2的值可能分别是"Age<65", "Age>=65"这种带有特殊符号的
#     # 这会导致在输出结果中,对应的列名为"Group_Age.65", "Group_Age..65"
#     # 导致后面的计算出错,所以强制转换
#     force_group_rename <- paste0("Group_", c(unique(as.character(resArr[,"group1"])), unique(as.character(resArr[,"group2"]))))
#     colnames(resArr)[(dim(resArr)[2]-1):dim(resArr)[2]] <- force_group_rename
#   }
#   # 是否针对compare_cols_list中列出的特定组进行统计学检验
#   if(!is.null(compare_cols_list)){
#     ggobj <- ggobj + stat_compare_means(comparisons=compare_cols_list, label=label)
#   }
#   # 设定主题
#   ggobj <- ggobj + theme_light()
#   # ggobj <- ggobj + theme_light_rotate45
#   # 注意，base_size和rotate_x_axis参数暂时废弃
#   # ggobj <- ggobj + theme_bw(base_size=fontsize)
#   if(!is.null(rotate_x_axis)){
#     ggobj <- ggobj + theme(axis.text.x = element_text(angle=rotate_x_axis))
#   }
#   if(!is.null(ylim))
#     ggobj <- ggobj+ylim(ylim)
#   # 输出文件
#   if(force_plot || any(resArr$p<0.05)){
#     checkDir(dirname(outfile))
#     ggsave(filename=outfile, plot=ggobj, width=width, height=height)
#   }
#   if(return_ggobj){
#     return(list(resArr=resArr, ggobj=ggobj))
#   }else{
#     return(resArr)
#   }
# }


# #' @author ZGX
# boxplot_ggplot_facet <- function(inputData_ggplot=NULL, outfile=NULL, x=NULL, y=NULL, group=NULL, facet.by=NULL, pval_group=NULL, compare_cols_list=NULL, scales="fixed",
#   test_method=c("wilcox.test", "t.test"), label="p.signif", plot_add=c("jitter", "none"), col_palette=c("lancet", "npg", "aaas", "jco", "ucscgb", "uchicago", "simpsons", "rickandmorty"), 
#   force_plot=FALSE, rotate_x_axis=NULL, recolnames=FALSE, ylim=NULL, fontsize=16, width=7, height=7){
#   library(ggpubr)
#   # data("ToothGrowth")
#   # inputData_ggplot <- ToothGrowth
#   # dose <- paste0("dose_", inputData_ggplot[,"dose"])
#   # inputData_ggplot[,"dose"] <- dose
#   # x <- "dose"
#   # y <- "len"
#   # group <- pval_group <- "supp"
#   # if(group_na_rm)
#   #   inputData_ggplot <- inputData_ggplot[which(!is.na(inputData_ggplot[,group])),] 
#   resArr <- NA
#   ggobj <- ggboxplot(inputData_ggplot, x=x, y=y, color=group, palette=col_palette[1], facet.by=facet.by, add=plot_add[1])
#   # 是否针对pval_group进行统计学检验
#   if(!is.null(pval_group)){
#     # ggobj <- ggobj + stat_compare_means(aes(group=pval_group))
#     if(!is.null(facet.by)){
#       pval_group <- x
#     }
#     if(is.null(label)){
#       drawExprs <- paste0("ggobj <- ggobj + stat_compare_means(aes(group=", pval_group, "), method='", test_method[1], "')")
#     }else{
#       drawExprs <- paste0("ggobj <- ggobj + stat_compare_means(aes(group=", pval_group, "), method='", test_method[1], "', label='", label, "')")
#     }
#     # 需要用表达式做。。。
#     eval(parse(text=drawExprs))
#     if(!is.null(facet.by)){
#       # 统计学检验
#       eval(parse(text=paste0("resArr <- as.data.frame(compare_means(", y, " ~ ", pval_group, ", inputData_ggplot, method='", test_method[1], "', group.by='", facet.by, "'), check.names=FALSE)")))
#       # 计算各组均值
#       mean_arr_list <- split(inputData_ggplot, f=inputData_ggplot[, facet.by])
#       mean_arr_list <- lapply(mean_arr_list, function(x, mean_group=pval_group){
#         tapply(x[,"value"], x[, mean_group], FUN=mean, na.rm=TRUE)
#       })
#       if(length(mean_arr_list)>1){
#         mean_arr <- Reduce("rbind", mean_arr_list)
#         colnames(mean_arr) <- paste0("Group_", colnames(mean_arr))
#         mean_arr <- data.frame(mean_arr, variable=names(mean_arr_list))
#         rownames(mean_arr) <- NULL
#       }else{
#         mean_arr <- data.frame(names(mean_arr_list), t(as.data.frame(mean_arr_list[[1]])))
#         colnames(mean_arr) <- c("variable", paste0("Group_", names(mean_arr_list[[1]])))
#         rownames(mean_arr) <- NULL
#       }
#       resArr <- merge(resArr, mean_arr, by="variable")
#     }else{
#       eval(parse(text=paste0("resArr <- as.data.frame(compare_means(", y, " ~ ", pval_group, ", inputData_ggplot, method='", test_method[1], "', group.by='", x, "'), check.names=FALSE)")))
#     }
#   }
#   # 是否对列名进行强行重命名
#   if(recolnames){
#     # 因为有的时候group1和group2的值可能分别是"Age<65", "Age>=65"这种带有特殊符号的
#     # 这会导致在输出结果中,对应的列名为"Group_Age.65", "Group_Age..65"
#     # 导致后面的计算出错,所以强制转换
#     force_group_rename <- paste0("Group_", c(unique(as.character(resArr[,"group1"])), unique(as.character(resArr[,"group2"]))))
#     colnames(resArr)[(dim(resArr)[2]-1):dim(resArr)[2]] <- force_group_rename
#   }
#   # 是否针对compare_cols_list中列出的特定组进行统计学检验
#   if(!is.null(compare_cols_list)){
#     ggobj <- ggobj + stat_compare_means(comparisons=compare_cols_list, label=label)
#   }
#   # 设定主题
#   ggobj <- ggobj + theme_light()
#   # ggobj <- ggobj + theme_light_rotate45
#   # 注意，base_size和rotate_x_axis参数暂时废弃
#   # ggobj <- ggobj + theme_bw(base_size=fontsize)
#   # if(!is.null(rotate_x_axis)){
#   #   ggobj <- ggobj + theme(axis.text.x = element_text(angle=rotate_x_axis))
#   # }
#   if(!is.null(ylim))
#     ggobj <- ggobj+ylim(ylim)
#     # ggobj <- ggobj+facet(scales=scales)
#   ggobj <- facet(p=ggobj, facet.by=facet.by, scales=scales)
#   # 输出文件
#   if(force_plot || any(resArr$p<0.05)){
#     ggsave(filename=outfile, plot=ggobj, width=width, height=height)
#   }
#   return(resArr)
# }
