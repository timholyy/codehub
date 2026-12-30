#05.11备注文件名称改为cluster差异物过少，结果不具备参考性.txt，方便生成报告及附件
#suppressMessages(library(ComplexHeatmap))
suppressMessages(library(ComplexHeatmap,lib.loc= "/database/metabolome/code_Version1/Cluster"))
suppressMessages(library(circlize))
library(stringr)
#options(warn = -1)
print("/database/metabolome/code_Version2/Cluster/norm_cluster_v2.R")
args <- commandArgs(T)
path <- as.character(args[1])
setwd(path)

resultdir <- list.dirs(getwd(),full.names = TRUE,recursive = FALSE) 
resultdir <- resultdir[grepl("_vs_|_",resultdir)] 
for (difdir in resultdir) {
print(difdir)
#ionlist <- c("neg","pos")
#for(i in 1:length(ionlist)) {
  #ion <- ionlist[i]
  #if(ion == "pos"){
  #   dataPath <- paste0(difdir,"/Cluster-pos/")
  # }else if(ion == "neg"){
  #   dataPath <- paste0(difdir,"/Cluster-neg/")
  # }else {
  #   ion <- ""
  # dataPath <- paste0(difdir,"/Cluster/")
  # }
  dataPath <- paste0(difdir,"/Cluster-Q350/")
  path_pack <- strsplit(difdir,"/")
  folder <- path_pack[[1]][length(path_pack[[1]])]
  ClusterPath <- paste0(path,"/报告及附件/附件2 Result/05. Bioinformatics Analysis/Hierarchical Clustering Analysis/",folder,"/")
  print(ClusterPath)
  dir.create(ClusterPath, recursive = T,showWarnings = F)
  
  data0 <- read.table(file = paste0(dataPath,"1.txt"), sep = "\t", header = T, row.names = 1, stringsAsFactors = F, check.names = F,quote = "")
  if(nrow(data0) == 0){
    cat("", file = paste0(dataPath,"无差异代谢物.txt"))
    cat("", file = paste0(ClusterPath,"无差异代谢物.txt"))
    next
  }
  data <- as.data.frame(t(apply(data0,1,scale)))
  colnames(data) <- colnames(data0)
  cluster_out <- data.frame(ID = rownames(data),data,check.names = F)
 
  write.table(cluster_out,file=paste0(dataPath,"cluster.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
  write.table(cluster_out,file= paste0(ClusterPath,"cluster.txt"),sep="\t",na=" ",row.names = FALSE, col.names =TRUE,quote=FALSE)
  
  if(nrow(data) > 4){
    max_row_width <- max(nchar(rownames(data)))
    max_col_height <- max(nchar(colnames(data)))
    pic_width <- (ncol(data) + max_row_width) * 0.35
    if(ncol(data) < 8){
      pic_width1 = 6
    }else pic_width1 = 6 + ncol(data) * 0.35
    pic_height <- (nrow(data) + max_col_height) / 6.5
    
    if(nrow(data) < 12){
      pic_height = 10
    }else if(nrow(data) < 22){
      pic_height = 10 + nrow(data)/6.5
    }else if(nrow(data) < 42){
      pic_height = 12 + nrow(data)/6.5
    }else if(nrow(data) < 102){
      pic_height = 18 + nrow(data)/6
    }else pic_height = nrow(data) * 0.4
    
    if(nrow(data) > 300) pic_height = 150
    if(ncol(data) > 250) pic_width = 150  
    if(pic_height < 20){
      col_dent_h = 1
      legend_h = pic_height*0.25
    }else if(pic_height < 80){
      col_dent_h = pic_height * 0.05
      legend_h = 7
    }else{
      col_dent_h = 5
      legend_h = 9
    }
    
    
    if(pic_width < 20){
      row_dent_w = 1
    }else row_dent_w = pic_width * 0.05
    
    col_fun <- colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
    legend_w <- pic_width*0.025
    if(legend_w > 0.6) legend_w = 0.5
    RowA <- rowAnnotation(foo=anno_text(rownames(data), which = "column"),
                          width = max_text_width(rownames(data))+unit(4, "mm"))
    ColA <- HeatmapAnnotation(bar=anno_text(colnames(data), which = "row"),
                              height = max_text_height(colnames(data))*max_col_height)
    bh <- pic_height * 0.025
    lr <- pic_width*0.025
    # cluster
    p <- Heatmap(data,
                 name = " ", 
                 col = col_fun, 
                 show_row_names = FALSE,
                 show_column_names = FALSE,
                 right_annotation = RowA,
                 bottom_annotation = ColA,
                 row_dend_side = "left",
                 row_names_gp = gpar(fontsize = 8, fontface = "plain"),
                 column_names_gp = gpar(fontsize = 10, fontface = "plain"),
                 heatmap_legend_param = list(color_bar = "continuous",legend_height=unit(legend_h,"cm"),
                                             grid_width = unit(legend_w, "cm")),
                 row_dend_width = unit(row_dent_w, "cm"),
                 clustering_distance_rows = "euclidean",
                 clustering_method_rows = "average",
                 cluster_columns = FALSE
    )
    
    pdf(file = paste0(ClusterPath,"cluster.pdf"), width = pic_width/2.4, height = pic_height/2)
    draw(p, padding=unit(c(0, lr, bh+col_dent_h, 0), "cm"),
         heatmap_legend_side="left")
    dev.off()
    
    png(filename = paste0(ClusterPath,"cluster.png"), width = pic_width*1.1, height = pic_height*1.2, units = "cm",res = 300)
    draw(p, padding=unit(c(0, lr, bh+col_dent_h, 0), "cm"),
         heatmap_legend_side="left")
    dev.off()
    while (!is.null(dev.list()))  dev.off()
    
    # cluster_sample
    p <- Heatmap(data,
                 name = " ",
                 col = col_fun,
                 show_row_names = FALSE,
                 show_column_names = FALSE,
                 right_annotation = RowA,
                 bottom_annotation = ColA,
                 row_dend_side = "left",
                 row_names_gp = gpar(fontsize = 8, fontface = "plain"),
                 column_names_gp = gpar(fontsize = 10, fontface = "plain"),                                      
                 heatmap_legend_param = list(color_bar = "continuous",legend_height=unit(legend_h,"cm"),
                                             grid_width = unit(legend_w, "cm")),
                 column_dend_height = unit(col_dent_h, "cm"),
                 row_dend_width = unit(row_dent_w, "cm"),
                 clustering_distance_rows = "euclidean",
                 clustering_distance_columns = "euclidean",
                 clustering_method_rows = "average",
                 clustering_method_columns = "average"
    )
    pdf(file = paste0(ClusterPath,"cluster_sample.pdf"), width = pic_width/2.4, height = pic_height/2)
    draw(p, padding=unit(c(0, lr, bh, 0), "cm"),
         heatmap_legend_side="left")
    dev.off()
    
    png(filename = paste0(ClusterPath,"cluster_sample.png"), width = pic_width*1.1, height = pic_height*1.2, units = "cm",res = 300)
    draw(p, padding=unit(c(0, lr, bh, 0), "cm"),
         heatmap_legend_side="left")
    dev.off()
    while (!is.null(dev.list()))  dev.off()
    
    if(nrow(data) > 45){
      pic_height = 20 # 当差异代谢物过多时，重新设置pic_height，防止cluster1、cluster1_sample过长
      col_dent_h = 1
    }
    
    # cluster1
    p <- Heatmap(data,
                 name = " ",
                 col = col_fun,
                 show_row_dend = FALSE,
                 show_row_names = FALSE,
                 show_column_names = FALSE,
                 bottom_annotation = ColA,
                 column_names_gp = gpar(fontsize = 10, fontface = "plain"),
                 heatmap_legend_param = list(color_bar="continuous",legend_height=unit(pic_height*0.25,"cm"),
                                             grid_width = unit(legend_w, "cm")),
                 cluster_columns = FALSE
                 
    )
    
    bh <- pic_height * 0.025
    lr <- pic_width*0.025
    pdf(file = paste0(ClusterPath,"cluster1.pdf"), width = pic_width1/3, height = pic_height/2.5)
    draw(p, padding=unit(c(0, lr, bh+col_dent_h, lr+legend_w), "cm"),
         heatmap_legend_side="left")
    dev.off()
    
    png(filename = paste0(ClusterPath,"cluster1.png"), width = pic_width1, height = pic_height, units = "cm",res = 300)
    draw(p, padding=unit(c(0, lr, bh+col_dent_h, lr+legend_w), "cm"),
         heatmap_legend_side="left")
    dev.off()
    while (!is.null(dev.list()))  dev.off()
    
    # cluster1_sample
    p <- Heatmap(data,
                 name = " ",
                 col = col_fun,
                 show_row_dend = FALSE,
                 show_row_names = FALSE,
                 show_column_names = FALSE,
                 bottom_annotation = ColA,
                 column_names_gp = gpar(fontsize = 10, fontface = "plain"),
                 heatmap_legend_param = list(color_bar = "continuous", legend_height = unit(pic_height*0.25, "cm"),
                                             grid_width = unit(legend_w, "cm")),
                 column_dend_height = unit(col_dent_h, "cm"),
                 clustering_distance_columns = "euclidean",
                 clustering_method_columns = "average"
                 
    )
    
    pdf(file = paste0(ClusterPath,"cluster1_sample.pdf"), width = pic_width1/3, height = pic_height/2.5)
    draw(p, padding=unit(c(0, lr, bh, lr+legend_w), "cm"),
         heatmap_legend_side="left")
    dev.off()
    
    png(filename = paste0(ClusterPath,"cluster1_sample.png"), width = pic_width1, height = pic_height, units = "cm",res = 300)
    draw(p, padding=unit(c(0, lr, bh, lr+legend_w), "cm"),
         heatmap_legend_side="left")
    dev.off()
    while (!is.null(dev.list()))  dev.off()
    
    list <- row.names(data)[row_order(p)]
    list <- as.data.frame(list)
    names(list) <- "Metabolite"
    write.csv(list, file = paste0(ClusterPath,"cluster_list.txt"), row.names = FALSE, quote = FALSE)
    
    # cluster_HAC
    data2 <- t(data)
    dist_sample <- dist(data2,method = "euclidean")
    model_hclust <- hclust(dist_sample, method = "average")
    
    w <- max(model_hclust$order)
    h <- max(model_hclust$height) - min(model_hclust$height)
    
    if(w < 10){
      w = 15
    }else if(w < 40){
      w = 15 + w/5
    }else w = w/2.25
    
    if(h < 8){
      h = 8
    }else if(h < 25){
      h = 8 + h/10
    }else h = 1 + h/3
    
    png(filename = paste0(ClusterPath,"cluster_HAC.png"), width = w, height = h * 2, units = "cm", res = 300)
    pdf(file = paste0(ClusterPath,"cluster_HAC.pdf"), width = w / 2, height = h) 
    plot(column_dend(p), main = "Hierarchical Clustering", xlab = "", ylab = "Height",sub = "", cex.lab = 1.2)
    #plot(model_hclust, main = "Hierarchical Clustering", xlab = "Samples", sub = "", cex.lab = 1.2)
    dev.off()
    plot(column_dend(p), main = "Hierarchical Clustering", xlab = "", ylab = "Height",sub = "", cex.lab = 1.2)
    #plot(model_hclust, main = "Hierarchical Clustering", xlab = "Samples", sub = "", cex.lab = 1.2)
    dev.off()
  }else cat("", file = paste0(ClusterPath,"cluster差异物过少，结果不具备参考性.txt"))
   
  #  }   for(i in 1:length(ionlist)) {
}
