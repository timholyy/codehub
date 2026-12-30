#' @TODO 绘制ComplexHeatmap

#' @param outfile 输出文件路径
#' @param heatmap_data_list 热图数据lsit，由getData_ComplexHeatmap函数产生，请仔细阅读该函数说明
#' @param anno_dis_list 离散型注释数据lsit，由getData_ComplexHeatmap函数产生，请仔细阅读该函数说明
#' @param anno_barplot_list 用于输出barplot注释的list，由getData_ComplexHeatmap函数产生，请仔细阅读该函数说明
#' @param anno_barplot_stack_list 用于输出堆栈barplot的数据list，由getData_ComplexHeatmap函数产生，请仔细阅读该函数说明
# 以上几个数据list，均形如：
# > anno_dis_list
# $name
# NULL
#
# $arr
#         Sex Effect_1st
# A01  Female         PD
# A02  Female         PD
# A03    Male         PR
# A04    Male         SD
# A05  Female         PD
# A06    Male         PD
#
# $annoType
# [1] "column"
#
# $cols
# $cols$Sex
#    Female      Male        NA
# "#E41A1C" "#377EB8" "#4DAF4A"
#
# $cols$Effect_1st
#        PD        PR        SD
# "#E41A1C" "#377EB8" "#4DAF4A"
#' @param column_order 列排序的依据，数值型向量，指定每一列的顺序
# 例如可以输入 column_order=order(anno_dis_list$arr$Effect_1st)
#' @param column_split 列分割依据，字符或因子型向量。
# 例如可以输入 column_split=anno_dis_list$arr$Effect_1st
# 如果想指定顺序，例如输出的热图以疗效分块，并按照PR, SD, PD的顺序排列，则
# column_split=factor(as.character(anno_dis_list$arr$Effect_1st), levels=c("PR", "SD", "PD")
#' @param cluster_rows 是否对行进行聚类
#' @param cluster_columns 是否对列进行聚类
#' @param vertical 是否纵向排版
#' @param clust_method 聚类用的距离计算方法，支持("euclidean", "maximum", "manhattan", "canberra", "binary", "minkowski", "pearson", "spearman", "kendall")
#' @param anno_right_list 在热图旁边，添加一个热图形式的注释。vertical=TRUE时，设置热图行的注释；vertical=FALSE时，设置热图列的注释
# anno_right_list= HeatmapAnnotation(df=anno_genes2, name="Group",
#     col = list(Group=c("CHOLESTEROL_BIOSYNTHESIS" = "#E41A1C", "GLYCOLYSIS" = "#377EB8")), which = "row") 
#' @param anno_heatmap_list 在热图旁边，添加一个热图形式的注释。vertical=TRUE时，设置热图行的注释；vertical=FALSE时，设置热图列的注释
#' @param width 输出的图片宽，默认为7 inches
#' @param height 输出的图片高，默认为7 inches
#' @returnType
#' @return
#
#' @author ZGX
getComplexHeatmap <- function(outfile=NULL, heatmap_data_list=NULL,
  anno_dis_list=NULL, anno_barplot_list=NULL, anno_barplot_stack_list=NULL, anno_right_list=NULL, anno_heatmap_list=NULL,
  column_order=NULL, row_order=NULL, column_split=NULL, row_split=NULL, cluster_rows=TRUE, cluster_columns=FALSE, clust_method="euclidean",
  vertical=TRUE, row_column_anno_list=NULL, show_row_names=TRUE, show_column_names=FALSE, width=7, height=7){
  library(ComplexHeatmap)
  library(circlize)
  checkDir(dirname(outfile))
  # =============================================================================================================================================
  # 生成热图注释
  # =============================================================================================================================================
  # 定义图例lsit
  anno_legend_list <- list()
  anno_list <- list()
  heatmap_list <- list()
  if(!is.null(anno_dis_list)){
    heatmapAnno_dis = HeatmapAnnotation(df=anno_dis_list$arr, col=anno_dis_list$cols, which=anno_dis_list$annoType, show_legend=FALSE)
    anno_list$heatmapAnno_dis <- heatmapAnno_dis
    # 构建legend list
    if(is.list(anno_dis_list$cols)){
      color_list <- anno_dis_list$cols
      lgd_anno_dis <- list()
      for(i in 1:length(color_list)){
        lgd_anno_dis[[i]] <- Legend(labels=names(color_list[[i]]), legend_gp=gpar(fill=color_list[[i]]), title=names(color_list)[i])
      }
    }else{
      lgd_anno_dis <- list(Legend(labels=names(anno_dis_list$cols), legend_gp=gpar(fill=anno_dis_list$cols), title=anno_dis_list$name))
    }
    anno_legend_list$lgd_anno_dis <- lgd_anno_dis
    # barplot_stack_cols <- getColors(pal_name="Set1", col_num=dim(anno_barplot_stack_list$arr)[2], pal_set="brewer", outfile=NULL, force=TRUE)
    # names(barplot_stack_cols) <- colnames(anno_barplot_stack_list$arr)
    # lgd_barplot_stack <- Legend(labels=names(barplot_stack_cols), legend_gp=gpar(fill=barplot_stack_cols), title=anno_barplot_stack_list$name)
    # anno_legend_list <- c(anno_legend_list, list(lgd_barplot_stack=lgd_barplot_stack))
  }
  if(!is.null(anno_barplot_list)){
    # 包含有多个anno_barplot
    if(length(anno_barplot_list$name)>1){
      heatmapAnno_barplot_list <- list()
      for(i in 1:length(anno_barplot_list$name)){
        # anno_barplot_list_tmp <- anno_barplot_list[[i]]
        drawExprs <- paste0("heatmapAnno_barplot_list[[i]] <- HeatmapAnnotation(", anno_barplot_list$name[i], "=anno_barplot(anno_barplot_list$arr[,", i, "], border=TRUE, gp=gpar(fill=anno_barplot_list$cols, col=anno_barplot_list$cols)), which=anno_barplot_list$annoType, show_legend=FALSE, height=unit(1, 'inches'))")
        eval(parse(text=drawExprs))
      }
      names(heatmapAnno_barplot_list) <- paste0("heatmapAnno_barplot_", 1:length(anno_barplot_list$name))
      anno_list <- c(anno_list, heatmapAnno_barplot_list)
    }else{
      # 包含有一个anno_barplot
      #heatmapAnno_barplot <- HeatmapAnnotation(name=anno_barplot_list$name, value=anno_barplot_list$arr, fun=anno_barplot, which=anno_barplot_list$annoType, gp=gpar(col=anno_barplot_list$cols), show_legend=TRUE)
      drawExprs <- paste0("heatmapAnno_barplot <- HeatmapAnnotation(", anno_barplot_list$name, "=anno_barplot(anno_barplot_list$arr, border=TRUE, gp=gpar(fill=anno_barplot_list$cols, col=anno_barplot_list$cols)), which=anno_barplot_list$annoType, show_legend=FALSE, height=unit(1, 'inches'))")
      eval(parse(text=drawExprs))
      anno_list$heatmapAnno_barplot <- heatmapAnno_barplot
    }

  }
  if(!is.null(anno_barplot_stack_list)){
    drawExprs <- paste0("heatmapAnno_barplot_stack = HeatmapAnnotation(", anno_barplot_stack_list$name, "=anno_barplot(anno_barplot_stack_list$arr, gp = gpar(fill=anno_barplot_stack_list$cols, col=anno_barplot_stack_list$cols)), which=anno_barplot_list$annoType, show_legend=FALSE, height=unit(2, 'inches'))")
    eval(parse(text=drawExprs))
    #drawExprs <- paste0("heatmapAnno_barplot <- HeatmapAnnotation(", anno_barplot_list$name, "=anno_barplot(anno_barplot_list$arr, border=TRUE, gp=gpar(fill=anno_barplot_list$cols, col=anno_barplot_list$cols)), which=anno_barplot_list$annoType, show_legend=TRUE)")
    #heatmapAnno_barplot_stack = HeatmapAnnotation(name=anno_barplot_stack_list$name, anno_barplot(anno_barplot_stack_list$arr, gp = gpar(fill=anno_barplot_stack_list$cols, col=anno_barplot_stack_list$cols)), which=anno_barplot_list$annoType, show_legend=TRUE)
    anno_list$heatmapAnno_barplot_stack <- heatmapAnno_barplot_stack
    # 构建legend list
    lgd_barplot_stack <- list(Legend(labels=names(anno_barplot_stack_list$cols), legend_gp=gpar(fill=anno_barplot_stack_list$cols), title=anno_barplot_stack_list$name))
    anno_legend_list$lgd_barplot_stack <- lgd_barplot_stack
  }

  # =============================================================================================================================================
  # 配置热图主体
  # =============================================================================================================================================
  # 配置热图颜色
  heatmap_colorkey <- NULL
  # 计算热图矩阵的取值范围(5%-95%分位数)
  heatmap_colorkey_range <- round(range(quantile(na.omit(as.numeric(as.matrix(heatmap_data_list$arr))), probs=c(0.05, 0.95))), digits=1)
  # 设定colorkey
  if(all(heatmap_colorkey_range>=0) || all(heatmap_colorkey_range<=0)){
    heatmap_colorkey = colorRamp2(heatmap_colorkey_range, heatmap_data_list$cols)
  }else{
    heatmap_colorkey = colorRamp2(c(heatmap_colorkey_range[1], 0, heatmap_colorkey_range[2]), heatmap_data_list$cols)
  }
  #' @param row_anno_list 在vertical=TRUE时，设置该参数可以设置热图行的注释
  #' @param column_anno_list 在vertical=FALSE时，设置该参数可以设置热图列的注释
  if(!is.null(anno_heatmap_list)){
    # 配置热图颜色
    anno_heatmap_colorkey <- NULL
    # 计算热图矩阵的取值范围(5%-95%分位数)
    anno_heatmap_colorkey_range <- round(range(quantile(na.omit(as.numeric(as.matrix(anno_heatmap_list$arr))), probs=c(0.05, 0.95))), digits=1)
    # 设定colorkey
    if(all(anno_heatmap_colorkey_range>=0) || all(anno_heatmap_colorkey_range<=0)){
      anno_heatmap_colorkey = colorRamp2(anno_heatmap_colorkey_range, anno_heatmap_list$cols)
    }else{
      anno_heatmap_colorkey = colorRamp2(c(anno_heatmap_colorkey_range[1], 0, anno_heatmap_colorkey_range[2]), anno_heatmap_list$cols)
    }
    if(anno_heatmap_list$annoType=="row"){
      drawExprs <- paste0("heatmapAnno_heatmap <- rowAnnotation(", anno_heatmap_list$name, "=anno_heatmap_list$arr, pch=anno_heatmap_list$pch, col=list(", anno_heatmap_list$name, "=anno_heatmap_colorkey))")
      eval(parse(text=drawExprs))
      # anno_list$heatmapAnno_heatmap <- heatmapAnno_heatmap
      # 生成热图
      heatmap_res <- Heatmap(t(heatmap_data_list$arr), left_annotation=heatmapAnno_heatmap, right_annotation=anno_right_list, row_order=row_order, column_order=column_order, column_split=column_split, row_split=row_split,
        cluster_rows=cluster_rows, cluster_columns=cluster_columns,
        col=heatmap_colorkey, row_title=heatmap_data_list$name, heatmap_legend_param=list(title=heatmap_data_list$name),
        border=TRUE, show_column_dend=FALSE, show_row_dend=cluster_rows, clustering_distance_rows=clust_method[1], clustering_distance_columns=clust_method[1], 
        show_row_names=show_row_names, show_column_names=show_column_names, cluster_column_slices=FALSE)
        # 如果热图很大，则需要使用raster
    }else{
      # anno_heatmap_colorkey(anno_heatmap_list$arr)
    }
    # 构建legend list
    # lgd_barplot_stack <- list(Legend(labels=names(anno_barplot_stack_list$cols), legend_gp=gpar(fill=anno_barplot_stack_list$cols), title=anno_barplot_stack_list$name))
    # anno_legend_list$lgd_barplot_stack <- lgd_barplot_stack
  }else{
    # 生成热图
    heatmap_res <- Heatmap(t(heatmap_data_list$arr), right_annotation=anno_right_list, column_order=column_order, column_split=column_split, row_split=row_split, cluster_rows=cluster_rows, cluster_columns=cluster_columns,
      col=heatmap_colorkey, row_title=heatmap_data_list$name, heatmap_legend_param=list(title=heatmap_data_list$name),
      border=TRUE, show_column_dend=FALSE, show_row_dend=cluster_rows, clustering_distance_rows=clust_method[1], clustering_distance_columns=clust_method[1], 
      show_row_names=show_row_names, show_column_names=show_column_names, cluster_column_slices=FALSE)
      # 如果热图很大，则需要使用raster
      # use_raster=TRUE, raster_quality=2, raster_device="png")
  }
  drawExprs <- "heatmap_res"
  if(vertical){
    if(length(anno_list)>0){
      drawExprs <- paste0(paste(paste0("anno_list[[", 1:length(anno_list), "]]"), collapse=" %v% "), " %v% heatmap_res")
    }
  }else{
    if(length(anno_list)>0){
      drawExprs <- paste0(paste(paste0("anno_list[[", 1:length(anno_list), "]]"), collapse=" + "), " + heatmap_res")
    }
    # heatmapAnno_dis + anno_barplot_list + ht_zscore_stroma_orderby
  }
  # 需要解开一次list，否则出错
  anno_legend_list <- unlist(anno_legend_list, recursive=FALSE)
  drawExprs <- paste0("draw(", drawExprs, ", annotation_legend_list=anno_legend_list, merge_legend=TRUE)")
  #drawExprs <- paste0("draw(", drawExprs, ", merge_legend=TRUE)")
  print(drawExprs)
  pdf(outfile, width=width, height=height)
  eval(parse(text=drawExprs))
  dev.off()
  # 构建绘图表达式
  # plotExprs <- paste(paste0("heatmapList[[", 1:length(heatmapList), "]]"), collapse="+")
  # plotExprs <- paste0(plotExprs, "+heatmapRowAnno")
  # # 构建绘图表达式
  # drawExprs <- paste0("draw(", plotExprs, ", heatmap_legend_side='bottom')")
}
