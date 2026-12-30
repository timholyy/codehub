#' @TODO 对数据进行总体统计
#' @param inputArr 输入数据矩阵，data.frame，行为样本，列为特征
# > head(inputArr)
#     Lung_met       EGFR       RAC1         ALK      FGFR1        FLT3
# CLG        0 -1.4611972 -0.3081473  0.07319524 -0.4497465  0.65993937
# CYL        0 -1.2593713 -0.6585792 -0.63305383  1.5161680 -0.84946722
# FWL        1  1.7051573  1.2816643 -0.08710579 -1.1518176  0.01983751
# GKL        0 -1.4306658  2.0298184 -0.63345267 -1.4973130 -1.11026458
# HXZ        0 -0.2456022 -1.7672042  1.90472747  0.3570722  1.38736126
# LBZ        9  0.7846588 -0.3501982 -0.55643154  1.7737365 -0.33463976
#' @param outDir 输出目录
#' @param dis_cols 离散型特征
#' @param con_cols 连续型特征
#' @param unique_id_col 数据的唯一ID列
#' @param group_col 数据分组列
#' @returnType list
#' @return 
#'
#' @author ZGX 
#
summary_data <- function(inputArr=NULL, outDir=NULL, dis_cols=NULL, con_cols=NULL, unique_id_col=NULL, group_col=NULL, boxplot_ncol=1, boxplot_nrow=1, split_heatmap=FALSE){
    # 离散型数据统计 -- barplot
    pdf(paste0(outDir, "barplot_dis.pdf"))
    summary_table_dis <- sapply(dis_cols, function(x){
        barplot(table(inputArr[, x]), main=x)
        return(table(inputArr[, x]))
    })
    dev.off()
    # 连续型数据统计 -- boxplot
    # inputArr_conv <- convArrType(inputArr=inputArr[, c(unique_id_col, group_col, con_cols)], keyCols=c(unique_id_col, group_col), valueCols=con_cols, wide2long=TRUE)
    # boxplot_res_list <- boxplot_ggplot2(inputData_ggplot=inputArr_conv, outfile=, x="variable", y="value", color=group_col, pval_group=group_col, paired = FALSE, force_plot=TRUE, width=13, height=7)
    boxplot_res <- boxplot_ggplot2_ggarrange(inputData_ggplot=inputArr, outfile=paste0(outDir, "boxplot_con.pdf"), features=con_cols, pval_group=group_col, paired = FALSE,
        label="p.signif", plot_add="jitter", col_palette="lancet", ncol=boxplot_ncol, nrow=boxplot_nrow, width=7*boxplot_ncol, height=7*boxplot_nrow)
    # 连续型数据统计 -- heatmap
    heatmap_data_list <- getData_ComplexHeatmap(name="zscore", inputArr=inputArr[,con_cols], heatmap_cols=c("blue", "white", "red"), anno_dis=FALSE, anno_cols_pal=NULL, annoType=NULL, pch=NA)
    if(split_heatmap){
        getComplexHeatmap(outfile=paste0(outDir, "heatmap_con_euclidean.pdf"), heatmap_data_list=heatmap_data_list,
            column_split=inputArr[,group_col], cluster_rows=TRUE, cluster_columns=TRUE, clust_method="euclidean")
        getComplexHeatmap(outfile=paste0(outDir, "heatmap_con_spearman.pdf"), heatmap_data_list=heatmap_data_list,
            column_split=inputArr[,group_col], cluster_rows=TRUE, cluster_columns=TRUE, clust_method="spearman")
        getComplexHeatmap(outfile=paste0(outDir, "heatmap_con_pearson.pdf"), heatmap_data_list=heatmap_data_list,
            column_split=inputArr[,group_col], cluster_rows=TRUE, cluster_columns=TRUE, clust_method="pearson")
    }else{
        anno_dis_list <- getData_ComplexHeatmap(name=NULL, inputArr=inputArr[, group_col, drop=FALSE], anno_dis=TRUE, anno_cols_pal="Set1", annoType="column")
        getComplexHeatmap(outfile=paste0(outDir, "heatmap_con_euclidean.pdf"), heatmap_data_list=heatmap_data_list, anno_dis_list=anno_dis_list,
            column_split=NULL, cluster_rows=TRUE, cluster_columns=TRUE, clust_method="euclidean")
        getComplexHeatmap(outfile=paste0(outDir, "heatmap_con_spearman.pdf"), heatmap_data_list=heatmap_data_list, anno_dis_list=anno_dis_list,
            column_split=NULL, cluster_rows=TRUE, cluster_columns=TRUE, clust_method="spearman")
        getComplexHeatmap(outfile=paste0(outDir, "heatmap_con_pearson.pdf"), heatmap_data_list=heatmap_data_list, anno_dis_list=anno_dis_list,
            column_split=NULL, cluster_rows=TRUE, cluster_columns=TRUE, clust_method="pearson")
    }

    # 返回结果
    res_list <- list(summary_dis=summary_table_dis, summary_con=boxplot_res)
    return(res_list)
}


# inputArr_conv <- convArrType(inputArr=inputArr[, c(unique_id_col, group_col, con_cols)], keyCols=c(unique_id_col, group_col), valueCols=con_cols, wide2long=TRUE)
#     boxplot_res_list <- boxplot_ggplot2(inputData_ggplot=inputArr_conv, outfile=paste0(outDir, "boxplot_con.pdf"), x="variable", y="value", color=group_col, pval_group=group_col, paired = FALSE, force_plot=TRUE, width=13, height=7)
    


# boxplot_res_list <- boxplot_ggplot2_ggarrange(inputData_ggplot=inputArr, outfile=paste0(outDir, "boxplot_con.pdf"), features=con_cols, pval_group=group_col, 
# paired = FALSE, force_plot=TRUE, width=13, height=7)

# inputData_ggplot=inputArr
#  outfile=paste0(outDir, "boxplot_con.pdf")
#   features=con_cols
#    pval_group=group_col
# paired = FALSE
#  width=24
#  height=14

# ncol=4
#  nrow=2




    
