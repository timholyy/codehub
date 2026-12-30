suppressMessages(library(ComplexHeatmap))
suppressMessages(library(circlize))

# 输入参数1：路径 输入参数2：颜色深度（0.5-1）
args <- commandArgs(T)
path <- as.character(args[1])
setwd(path)
col_number <- as.numeric(args[2])

data <- read.table(file = "cluster.txt", sep = "\t", header = T, row.names = 1, stringsAsFactors = F, check.names = F , quote = "")
# long_cn = colnames(data)
# ha_rot_cn = HeatmapAnnotation(text = anno_text(long_cn, rot = 0, offset = unit(2, "mm")))
row_height <- as.numeric(nrow(data))

pn.length <- max(nchar(rownames(data)))

######################################################################################
############################CLUSTER.PNG###############################################

if (row_height < 15){
  pdf(file = "cluster.pdf", width = ifelse(pn.length>40,25,10), height = 10, family="GB1") 
  png(filename = "cluster.png", width = ifelse(pn.length>40,60,20 + ifelse(ncol(data)>12,5,0)), height = 18, units = "cm",res = 600)   #row_height/3  
}else if (row_height < 30){
  pdf(file = "cluster.pdf", width = ifelse(pn.length>40,25,10), height = row_height/3, family="GB1")
  png(filename = "cluster.png", width = ifelse(pn.length>40,60,20 + ifelse(ncol(data)>12,5,0)), height = row_height/1.5, units = "cm",res = 600)
}else if (row_height < 45){
  pdf(file = "cluster.pdf", width = ifelse(pn.length>40,25,10), height = row_height/4.5, family="GB1")
  png(filename = "cluster.png", width = ifelse(pn.length>40,60,20 + ifelse(ncol(data)>12,5,0)), height = row_height/2.25, units = "cm",res = 600)
}else if (row_height < 60){
  pdf(file = "cluster.pdf", width = ifelse(pn.length>40,25,10), height = row_height/5, family="GB1")
  png(filename = "cluster.png", width = ifelse(pn.length>40,60,20 + ifelse(ncol(data)>12,5,0)), height = row_height/2.5, units = "cm",res = 600)
}else if (row_height > 800){
  pdf(file = "cluster.pdf", width = ifelse(pn.length>40,25,10), height = row_height/10, family="GB1")
  png(filename = "cluster.png", width = ifelse(pn.length>40,60,20 + ifelse(ncol(data)>12,5,0)), height = row_height/3, units = "cm",res = 100)   #row_height/3  width = 20
}else{
  pdf(file = "cluster.pdf", width = ifelse(pn.length>40,25,10), height = row_height/6, family="GB1")
  png(filename = "cluster.png", width = ifelse(pn.length>40,60,20 + ifelse(ncol(data)>12,5,0)), height = row_height/3, units = "cm",res = 300)   #row_height/3  width = 20
}

p <- Heatmap(data,
             #name = "",                                                        # 图例名称
             col = colorRamp2(c(-col_number, 0, col_number), c("blue", "white", "red")),     # 聚类图颜色
             column_names_side = "top",                                        # 样本聚类名位置
             #             show_column_names = FALSE,                                       
             row_dend_side = "left",                                           # 样本聚类树杈位置
             #             show_row_dend = FALSE,
             row_names_gp = gpar(fontsize = 8, fontface = "plain"),            # 蛋白id样式(字体及大小)
             column_names_gp = gpar(fontsize = 10, fontface = "plain"),        # 样本名样式(字体及大小)
             width = unit(ifelse(ncol(data)>12,15,8), "cm"),                                            
             heatmap_legend_param = list(title="",color_bar = "continuous",legend_direction="horizontal",  
                                         title_position = "topcenter",legend_width = unit(5, "cm")),    # 图例样式
             column_dend_height = unit(3, "cm"),                                                        # 样品树杈高度
             row_dend_width = unit(5, "cm"),                                                            # 蛋白树杈高度
             #             top_annotation = ha_rot_cn, 
             #             top_annotation_height = unit(4, "mm"),
             clustering_distance_rows = "euclidean",                           # 蛋白聚类距离
             #clustering_distance_columns = "euclidean",                       # 样品聚类距离
             clustering_method_rows = "average",                               # 蛋白聚类方法
             #clustering_method_columns = "average"                            # 样品聚类方法
             
             cluster_columns = FALSE                                           #不对样品聚类
)
p <- draw(p,heatmap_legend_side="bottom")                                      # 图例位置

dev.off()
p
dev.off()

######################################################################################
############################CLUSTER.PNG###############################################

if (row_height < 15){
  pdf(file = "cluster_sample.pdf", width = ifelse(pn.length>40,25,10), height = 10, family="GB1")
  png(filename = "cluster_sample.png", width = ifelse(pn.length>40,60,20 + ifelse(ncol(data)>12,5,0)), height = 18, units = "cm",res = 600)   #row_height/3  
}else if (row_height < 30){
  pdf(file = "cluster_sample.pdf", width = ifelse(pn.length>40,25,10), height = row_height/3, family="GB1")
  png(filename = "cluster_sample.png", width = ifelse(pn.length>40,60,20 + ifelse(ncol(data)>12,5,0)), height = row_height/1.5, units = "cm",res = 600)
}else if (row_height < 45){
  pdf(file = "cluster_sample.pdf", width = ifelse(pn.length>40,25,10), height = row_height/4.5, family="GB1")
  png(filename = "cluster_sample.png", width = ifelse(pn.length>40,60,20 + ifelse(ncol(data)>12,5,0)), height = row_height/2.25, units = "cm",res = 600)
}else if (row_height < 60){
  pdf(file = "cluster_sample.pdf", width = ifelse(pn.length>40,25,10), height = row_height/5, family="GB1")
  png(filename = "cluster_sample.png", width = ifelse(pn.length>40,60,20 + ifelse(ncol(data)>12,5,0)), height = row_height/2.5, units = "cm",res = 600)
}else if (row_height > 800){
  pdf(file = "cluster_sample.pdf", width = ifelse(pn.length>40,25,10), height = row_height/10, family="GB1")
  png(filename = "cluster_sample.png", width = ifelse(pn.length>40,60,20 + ifelse(ncol(data)>12,5,0)), height = row_height/3, units = "cm",res = 100)   #row_height/3  width = 20
}else{
  pdf(file = "cluster_sample.pdf", width = ifelse(pn.length>40,25,10), height = row_height/6, family="GB1")
  png(filename = "cluster_sample.png", width = ifelse(pn.length>40,60,20 + ifelse(ncol(data)>12,5,0)), height = row_height/3, units = "cm",res = 300)   #row_height/3  width = 20
}

p <- Heatmap(data,
             #name = "",                                                        # 图例名称
             col = colorRamp2(c(-col_number, 0, col_number), c("blue", "white", "red")),     # 聚类图颜色
             column_names_side = "top",                                        # 样本聚类名位置
             #             show_column_names = FALSE,                                       
             row_dend_side = "left",                                           # 样本聚类树杈位置
             #             show_row_dend = FALSE,
             row_names_gp = gpar(fontsize = 8, fontface = "plain"),            # 蛋白id样式(字体及大小)
             column_names_gp = gpar(fontsize = 10, fontface = "plain"),        # 样本名样式(字体及大小)
             width = unit(ifelse(ncol(data)>12,15,8), "cm"),                                            
             heatmap_legend_param = list(title="",color_bar = "continuous",legend_direction="horizontal",  
                                         title_position = "topcenter",legend_width = unit(5, "cm")),    # 图例样式
             column_dend_height = unit(3, "cm"),                                                        # 样品树杈高度
             row_dend_width = unit(5, "cm"),                                                            # 蛋白树杈高度
             #             top_annotation = ha_rot_cn, 
             #             top_annotation_height = unit(4, "mm"),
             clustering_distance_rows = "euclidean",                           # 蛋白聚类距离
             clustering_distance_columns = "euclidean",                       # 样品聚类距离
             clustering_method_rows = "average",                               # 蛋白聚类方法
             clustering_method_columns = "average"                            # 样品聚类方法
             
             #cluster_columns = FALSE                                           #不对样品聚类
)
p <- draw(p,heatmap_legend_side="bottom")                                      # 图例位置

dev.off()
p
dev.off()

list <- row.names(data)[row_order(p)]
list <- as.data.frame(list)
names(list) <- "Protein id"
write.csv(list, file = "cluster_list.txt", row.names = FALSE, quote = FALSE)

######################################################################################
############################CLUSTER_thumbnail.png#####################################

png(filename = "cluster1.png", width = 12 + ifelse(ncol(data)>12,5,0), height = 10, units = "cm", res = 300)  #height = 15
pdf(file = "cluster1.pdf", width = 6 + ifelse(ncol(data)>12,5,0), height = 4, family="GB1")				  #height = 6
p <- Heatmap(data,
             #name = "",
             col = colorRamp2(c(-col_number, 0, col_number), c("blue", "white", "red")),
             column_names_side = "top",
             show_row_dend = FALSE,                                            # 不显示蛋白树杈
             show_row_names = FALSE,                                           # 不显示蛋白id
             column_names_gp = gpar(fontsize = 10, fontface = "plain"),
             width = unit(ifelse(ncol(data)>12,10,5), "cm"),
             heatmap_legend_param = list(title="",color_bar="continuous",legend_height=unit(4,"cm"),
                                         grid_width = unit(0.5, "cm")),
             column_dend_height = unit(3, "cm"),
             clustering_distance_rows = "euclidean",
             #clustering_distance_columns = "euclidean",
             clustering_method_rows = "average",
             #clustering_method_columns = "average"
             
             cluster_columns = FALSE                                           #不对样品聚类
)
p
dev.off()
p
dev.off()

######################################################################################
############################CLUSTER_thumbnail.png#####################################

png(filename = "cluster1_sample.png", width = 12 + ifelse(ncol(data)>12,5,0), height = 12, units = "cm", res = 300)  #height = 15
pdf(file = "cluster1_sample.pdf", width = 6 + ifelse(ncol(data)>12,5,0), height = 6, family="GB1")				  #height = 6
p <- Heatmap(data,
             #name = "",
             col = colorRamp2(c(-col_number, 0, col_number), c("blue", "white", "red")),
             column_names_side = "top",
             show_row_dend = FALSE,                                            # 不显示蛋白树杈
             show_row_names = FALSE,                                           # 不显示蛋白id
             column_names_gp = gpar(fontsize = 10, fontface = "plain"),
             width = unit(ifelse(ncol(data)>12,10,5), "cm"),
             heatmap_legend_param = list(title="",color_bar="continuous",legend_height=unit(4,"cm"),
                                         grid_width = unit(0.5, "cm")),
             column_dend_height = unit(1, "cm"),
             clustering_distance_rows = "euclidean",
             clustering_distance_columns = "euclidean",
             clustering_method_rows = "average",
             clustering_method_columns = "average"
             
             #cluster_columns = FALSE                                           #不对样品聚类
)
p
dev.off()
p
dev.off()



######################################################################################
############################CLUSTER_sample.png########################################

png(filename = "cluster_HAC.png", width = 20 + ifelse(ncol(data)>12,5,0), height = 18, units = "cm", res = 300)
pdf(file = "cluster_HAC.pdf", width = 6 + ifelse(ncol(data)>12,5,0), height = 6, family="GB1")
data2 <- t(data)
dist_sample <- dist(data2)
model_hclust <- hclust(dist_sample, method = "average")

plot(model_hclust, main = "Hierarchical Clustering", xlab = "Samples", sub = "", cex.lab=1.2)
dev.off()
plot(model_hclust, main = "Hierarchical Clustering", xlab = "Samples", sub = "", cex.lab=1.2)
dev.off()
