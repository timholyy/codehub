#' @TODO 绘制EnrichedHeatmap
#' @param inputArrList 经过转化的矩阵list，必须有名字
#' 一般来说矩阵数据来源于DeepTools computeMatrix函数返回的gz文件，
#' 读入之后经过getSplitArrFromDeepTools处理为数值矩阵list，
#' 随后再用EnrichedHeatmap.convArr2normalizeToMatrix转化为标准输入矩阵的list
#' @param prefix 输出文件前缀，NULL的话直接画图
#' @param inputRowAnno 热图的行注释，输入data.frame，必须有列名，目前支持“分类”的注释（不是连续的值）
#' @param k kmeans聚类的类数，NULL不聚类
#' @param km 即kmeans聚类的结果，用来跳过kmeans聚类过程，适用于重复结果或者在已有结果上额外添加一些新的信号track，默认为NULL
#' @param orderCluster 只在k!=NULL有效，是否在每个类中再进行一次层次聚类，该函数去掉了
#' @param groupCols kmeans聚类的颜色
#' @param top_annotation 热图上方的注释，默认是信号密度, NULL不显示
#' @param colSpace 颜色空间,输入list或向量，如果是list，则要求于inputArrList长度一致
#' @param comparableColSpace 颜色空间是否可以比较，如果是TRUE，则将所有热图的颜色空间设置为相同的空间，否则的话，每个heatmap都有各自的颜色空间
#' @param axis_name 热图的x轴标签
#' @param outFormat 输出文件格式，默认为pdf
#' @param showLegend 是否显示legend
#' @param use_raster 是否用光栅显示 heatmap body（默认TRUE，否则绘制出的信号热图会有非常多的元素，不利于后期使用AI修改）
#' @param raster_device 可选的光栅方法，默认png
#' @param raster_quality 光栅质量，设为1最低，默认设为5（a value set to larger than 1 will improve the quality of the raster image）
#' @param width 输出的图片宽，默认为7，注意如果输出png的话，width和height需要至少为480，或者设置为NULL，让程序自动运行
#' @param height 输出的图片高，默认为7
#' @returnType resList，聚类后的信号矩阵list，如果k=NULL，则返回NA
#' @return NULL
#
#' @author ZGX
# inputArrList=NULL;
# prefix=NULL;inputRowAnno=NULL; k=3; km=NULL; orderCluster=TRUE;
#   groupCols=brewer.pal(n=k, name="Paired");
#  colSpace=c("white", "red");
#  comparableColSpace=TRUE; inputRowAnnoColsList=NULL;
#   top_annotation=HeatmapAnnotation(lines=anno_enriched(gp=gpar(col=groupCols)));
#   axis_name=c("-1kb", "Mid", "1kb"); outFormat=c("png", "pdf");
#   showLegend=TRUE; use_raster=TRUE;
#   raster_device = c("png", "jpeg", "tiff", "CairoPNG", "CairoJPEG", "CairoTIFF");
#   raster_quality = 5;
#
# inputArrList=inputTmp; prefix=outTmp; inputRowAnno=NULL;
# 		k=4; km=clusterAnnoList[[i]]; orderCluster=FALSE;
#  colSpace=colSpaceTmp; inputRowAnnoColsList=inputRowAnnoColsList;
# 		axis_name=c("-1kb", "Mid", "1kb"); showLegend=TRUE;
# 		use_raster=TRUE; raster_device="png"; raster_quality=5; outFormat="pdf"
#
getEnrichedHeatmap <- function(inputArrList=NULL, prefix=NULL, inputRowAnno=NULL,
  k=3, km=NULL, orderCluster=TRUE, log2cluster=TRUE,
  groupCols=brewer.pal(n=k, name="Paired"), colSpace=c("white", "red"), inputRowAnnoColsList=NULL, comparableColSpace=FALSE,
  top_annotation=HeatmapAnnotation(lines=anno_enriched(gp=gpar(col=groupCols))),
  axis_name=c("-1kb", "Mid", "1kb"), outFormat=c("pdf", "png"),
  showLegend=TRUE, use_raster=TRUE,
  raster_device = c("png", "jpeg", "tiff", "CairoPNG", "CairoJPEG", "CairoTIFF"),
  raster_quality = 5, width=7, height=7){

  library(RColorBrewer)
  library(EnrichedHeatmap)
  # 有可能会有重复的name，校正这个问题
  nameTmp <- names(inputArrList)
  duplicatedIdx <- which(duplicated(nameTmp))
  if(length(duplicatedIdx)>0){
    nameTmp[duplicatedIdx] <- paste(nameTmp[duplicatedIdx], 1:length(duplicatedIdx), sep="_")
    names(inputArrList) <- nameTmp
  }
  # 是否聚类
  if(!is.null(k)){
    print("Clustering ...")
    if(is.null(km)){
      print("Calculating clusters...")
      # kmeans聚类
      inputArr4km <- do.call("cbind", inputArrList)
      if(log2cluster){
        inputArr4km <- log2(inputArr4km+1)
      }
      km <- kmeans(inputArr4km, centers=k)$cluster
    }else{
      print("Using input clusters...")
    }
    # 输出每类的样本数
    print("Number of samples in each cluster:")
    print(table(km))
    resList <- lapply(inputArrList, function(x, clusters=km){
      return(data.frame(x, clusters=clusters))
    })
    # 设置热图左侧的类别图例
    partition <- paste0("c", km)
    clusterNames <- sort(unique(partition))
    #groupCols <- 1:length(clusterNames)
    #groupCols <- c("red", "blue", "black", "green")
    #lgd <- Legend(at=clusterNames, title="Clusters", type="lines", legend_gp=gpar(col=groupCols))

    #     whatshow=c("all", "heatmap"), legend=TRUE
    #
    # whatshow=="all"
    ht_list <- Heatmap(partition, col=structure(groupCols, names=clusterNames), name="Clusters",
      show_row_names = FALSE, width = unit(3, "mm"), show_heatmap_legend=showLegend,
      use_raster=use_raster, raster_device = raster_device[1], raster_quality = raster_quality)
    # 计算 Heatmap 对象
    print("Calculating heatmapList ...")

    # 合并所有矩阵，以获得最大最小值
    inputTmp2 <- do.call("rbind", inputArrList)
    common_min <- floor(min(inputTmp2))
    common_max <- ceiling(max(inputTmp2))
    print("Range across all matrix is:")
    print(c(common_min, common_max))
    # If you want colors in parallel heatmaps comparable, I would suggest to use a color mapping function. E.g.
    #
    # common_min = min(c(mat1, mat2))
    # common_max = max(c(mat1, mat2))
    # col_fun = circlize::colorRamp2(c(common_min, common_max), c("white", "red"))
    # Heatmap(..., col = col_fun) + Heatmap(..., col = col_fun)

    heatmapList <- list()
    for(i in 1:length(inputArrList)){
      if(is.list(colSpace)){
        colSpaceTmp <- colSpace[[i]]
      }else{
        colSpaceTmp <- colSpace
      }
      # 是否将所有颜色统一到一个scale
      if(comparableColSpace){
        print("Using same color scale for each heatmap ...")
        colSpaceTmp <- circlize::colorRamp2(c(common_min, common_max), colSpaceTmp)
      }
      print("Input color space: ")
      print(colSpaceTmp)
      heatmapList[[i]] <- EnrichedHeatmap(inputArrList[[i]],
        column_title=names(inputArrList)[i],
        name=names(inputArrList)[i],
        top_annotation=top_annotation,
        col=colSpaceTmp,
        axis_name=axis_name,
        cluster_rows=FALSE,
        pos_line=FALSE,
        border=FALSE,
        show_heatmap_legend=showLegend,
        use_raster=use_raster,
        raster_device = raster_device[1],
        raster_quality = raster_quality
      )
    }
    # draw(ht_list+heatmapList[[1]]+heatmapList[[2]]+heatmapList[[3]]+heatmapList[[4]]+heatmapList[[5]]+heatmapList[[6]], split=km, heatmap_legend_side='bottom', show_annotation_legend=FALSE)
    # draw(heatmapList[[1]]+heatmapList[[2]]+heatmapList[[3]]+heatmapList[[4]]+heatmapList[[5]]+heatmapList[[6]], split=km, heatmap_legend_side='bottom')
    # 构建绘图表达式
    # plotExprs <- paste(paste0("heatmapList[[", 1:length(heatmapList), "]]"), collapse="+")
    # drawExprs <- paste0("draw(ht_list+", plotExprs, ", split=km, heatmap_legend_side='bottom')")
    # draw(object,
    #     padding = unit(c(2, 2, 2, 2), "mm"),
    #     newpage = TRUE,
    #     row_title = character(0),
    #     row_title_side = c("left", "right"),
    #     row_title_gp = gpar(fontsize = 14),
    #     column_title = character(0),
    #     column_title_side = c("top", "bottom"),
    #     column_title_gp = gpar(fontsize = 14),
    #     heatmap_legend_side = c("right", "left", "bottom", "top"),
    #     show_heatmap_legend = TRUE,
    #     heatmap_legend_list = list(),
    #     annotation_legend_side = c("right", "left", "bottom", "top"),
    #     show_annotation_legend = TRUE,
    #     annotation_legend_list = list(),
    #     gap = unit(3, "mm"),
    #     main_heatmap = which(sapply(object@ht_list, inherits, "Heatmap"))[1],
    #     row_dend_side = c("original", "left", "right"),
    #     row_sub_title_side = c("original", "left", "right"), ...)
    # https://www.rdocumentation.org/packages/ComplexHeatmap/versions/1.10.2/topics/draw-HeatmapList-method

    # 是否在每一类中进一步进行层次聚类
    # if(orderCluster){
    #   print("Odering samples in clusters ...")
    #   library(dendextend)
    #   row_order <- list()
    #   for(i in 1:length(unique(km))){
    #     li <- km==i
    #     row_odi <- hclust(dist(inputArr4km[which(li), ]))$order
    #     row_order[[i]] <- which(li)[row_odi]
    #   }
    #   # 返回每一类的层次聚类排序
    #   row_order <- unlist(row_order)
    #   # 修改绘图表达式
    #   drawExprs <- paste0("draw(ht_list+", plotExprs, ", split=km, row_order=row_order, heatmap_legend_side='bottom')")
    # }
    # 是否聚类
  }else{
    # 不聚类
    # 计算 Heatmap 对象
    heatmapList <- list()
    for(i in 1:length(inputArrList)){
      if(is.list(colSpace)){
        colSpaceTmp <- colSpace[[i]]
        print(paste("Input color space list, length:", length(colSpaceTmp)))
      }else{
        colSpaceTmp <- colSpace
      }
      heatmapList[[i]] <- EnrichedHeatmap(inputArrList[[i]],
        column_title=names(inputArrList)[i],
        name=names(inputArrList)[i],
        col=colSpaceTmp,
        axis_name=axis_name,
        cluster_rows=FALSE,
        pos_line=FALSE,
        border=FALSE
      )
    }
    resList <- NA
    # 构建绘图表达式
    # plotExprs <- paste(paste0("heatmapList[[", 1:length(heatmapList), "]]"), collapse="+")
    # drawExprs <- paste0("draw(", plotExprs, ", heatmap_legend_side='bottom')")
  }

  if(!is.null(inputRowAnno)){
    if(is.null(dim(inputRowAnno))){
			inputRowAnno <- as.matrix(inputRowAnno)
			colnames(inputRowAnno) <- "Type"
		}
    print("Adding row annotations ...")
    rowAnnoNames <- colnames(inputRowAnno)
    colAnnoList <- list()
    if(is.null(inputRowAnnoColsList)){
      # 自动化颜色匹配
      for(i in 1:dim(inputRowAnno)[2]){
        colsNameTmp <- as.character(unique(inputRowAnno[,i]))
        colsTmp <- brewer.pal(n=length(colsNameTmp), name="Set1");
        names(colsTmp) <- colsNameTmp
        naIdx <- c(which(names(colsTmp)=="none"), which(names(colsTmp)=="None"), which(names(colsTmp)=="NA"))
        if(length(naIdx)>0)
          colsTmp[naIdx] <- "#d4d4d4"
        colAnnoList[[i]] <- colsTmp
      }
      names(colAnnoList) <- rowAnnoNames
    }else{
      colAnnoList <- inputRowAnnoColsList
    }
    #inputRowAnno <- rowAnno.list[[i]]
    #colAnnoList <- list(regionType=colsTmp)
    # c("allInOverlaps"="grey", "oddInOverlaps"="red", "evenInOverlaps"="blue", "outOverlaps"="green")
    #
    # rowAnno <- rowAnnotation(gene_len = row_anno_points(log10(width(g_chr1) + 1), size = unit(1, "mm"),
    #         gp = gpar(col = "#00000040"), axis = TRUE), width = unit(4, "cm"))
    heatmapRowAnno <- HeatmapAnnotation(inputRowAnno, which="row", width=unit(4*dim(inputRowAnno)[2], "mm"), col=colAnnoList)
    # 构建绘图表达式
    plotExprs <- paste(paste0("heatmapList[[", 1:length(heatmapList), "]]"), collapse="+")
    plotExprs <- paste0(plotExprs, "+heatmapRowAnno")
  }else{
    # 构建绘图表达式
    plotExprs <- paste(paste0("heatmapList[[", 1:length(heatmapList), "]]"), collapse="+")
  }
  print("Heatmap plotting command is : ")
  # 构建绘图表达式
  if(!is.null(k)){
    drawExprs <- paste0("draw(ht_list+", plotExprs, ", split=km, heatmap_legend_side='bottom')")
  }else{
    drawExprs <- paste0("draw(", plotExprs, ", heatmap_legend_side='bottom')")
  }
  print(drawExprs)
  # 输出热图
  print("Plotting ...")
  if(is.null(prefix)){
    eval(parse(text=drawExprs))
  }else{
    if(outFormat[1]=="png"){
      if(is.null(width)){
        png(paste0(prefix, ".png"), width=100*(length(heatmapList)+1), height=580)
        eval(parse(text=drawExprs))
        dev.off()
      }else{
        png(paste0(prefix, ".png"), width=width, height=height)
        eval(parse(text=drawExprs))
        dev.off()
      }
    }else if(outFormat[1]=="pdf"){
      pdf(paste0(prefix, ".pdf"), width=width, height=height)
      eval(parse(text=drawExprs))
      dev.off()
    }else{
      print("Correct output format is required")
    }
  }
  return(resList)
}

# Hi, the package only allows k-means clustering by one matrix, but actually you can perform clustering on the combined matrix and pass the group classification to the EnrichedHeatmap() function:
# mat1 = normalizeToMatrix(peak1, tss)
# mat2 = normalizeToMatrix(peak2, tss)
# mat = cbind(mat1, mat2)
# km = kmeans(mat)$cluster
#
# EnrichedHeatmap(mat1, split = km, cluster_rows = TRUE) + EnrichedHeatmap(mat2)
# # or
# ht_list = EnrichedHeamtap(mat1) + EnrichedHeatmap(mat2)
# draw(ht_list, main_heatmap = 1, split = km, cluster_rows = TRUE)
#
# If the hierarchical clustering is also applied on the combined matrix:
#
# mat1 = normalizeToMatrix(peak1, tss)
# mat2 = normalizeToMatrix(peak2, tss)
# mat = cbind(mat1, mat2)
# km = kmeans(mat)$cluster
#
# library(dendextend)
# l1 = km == 1
# row_od1 = hclust(dist(mat[l1, ]))$order
# l2 = km == 2
# row_od2 = hclust(dist(mat[l2, ]))$order
# row_order = c(which(l1)[row_od1],
#               which(l2)[row_od2])
#
# ht_list = EnrichedHeamtap(mat1) + EnrichedHeatmap(mat2)
# draw(ht_list, main_heatmap = 1, split = km, row_order = row_order)
# In above code, we applied row clustering for group 1 and group2 separately, and then construct the row order based on the order of the two clusterings.
