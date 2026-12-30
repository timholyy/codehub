# 优化
suppressMessages(library(ComplexHeatmap))   #禁止加载包语句出现（节省界面
suppressMessages(library(circlize))

# 输入参数1：路径      输入参数2：颜色深度（已固定为2）
args <- commandArgs(T)
path <- as.character(args[1])
setwd(path)
# col_number <- 2      #          TQ修改：固定参数为2，下次不用再输入，若需要调整就再调数值
#col_number <- as.numeric(args[2])  
data <- read.table(file = "cluster.txt", sep = "\t", header = T, row.names = 1, stringsAsFactors = F, check.names = F,quote = "")
#data <- read.table(file = "cluster.txt", sep = "\t", header = T, row.names = 1, stringsAsFactors = F, check.names = F,quote = "",fileEncoding="UTF-8")
# long_cn = colnames(data)
# ha_rot_cn = HeatmapAnnotation(text = anno_text(long_cn, rot = 0, offset = unit(2, "mm")))
row_height <- as.numeric(nrow(data))

max_name_width <- as.numeric(max(nchar(row.names(data))))          #nchar()字符长度，返回为数值
if (max_name_width > 40){
  pic_width <- 1/3*max_name_width + 5           #控制.png与pdf画布大小，当样本名超出画布时，可延长画布宽度
}else{
  pic_width <- 20
}

######################################################################################
############################CLUSTER.PNG与pdf画布的宽与长################################
# col_fun <- colorRamp2(seq(min(data, na.rm = T), max(data, na.rm = T), length = 3), c("blue", "white", "red"))
col_fun <- colorRamp2(seq(-2, 2, length = 3), c("blue", "white", "red"))
if (row_height < 11){
  pdf(file = "cluster.pdf", width = pic_width/2.5, height = 5)                     
  png(filename = "cluster.png", width = pic_width, height = 9, units = "cm",res = 600)   #row_height/3  
}else if (row_height < 15){
  pdf(file = "cluster.pdf", width = pic_width/2.5, height = 7)                     
  png(filename = "cluster.png", width = pic_width, height = 12, units = "cm",res = 600)   #row_height/3  
}else if (row_height < 30){
  pdf(file = "cluster.pdf", width = pic_width/2.5, height = row_height/3)             
  png(filename = "cluster.png", width = pic_width, height = row_height/1.5, units = "cm",res = 600)
  #     修改unit宽度后，name超出画布
}else if (row_height < 45){
  pdf(file = "cluster.pdf", width = pic_width/2.5, height = row_height/4.5)             
  png(filename = "cluster.png", width = pic_width, height = row_height/2.25, units = "cm",res = 600)
}else if (row_height < 60){
  pdf(file = "cluster.pdf", width = pic_width/2.5, height = row_height/5)           
  png(filename = "cluster.png", width = pic_width, height = row_height/2.5, units = "cm",res = 600)
#}else if (row_height < 86){
#  pdf(file = "cluster.pdf", width = pic_width/2, height = row_height/5)           
#  png(filename = "cluster.png", width = pic_width*1.2, height = row_height/2.5, units = "cm",res = 600)
}else{
  pdf(file = "cluster.pdf", width = pic_width/2.5, height = row_height/6)                                            #row_height/6  width = 10
  png(filename = "cluster.png", width = pic_width, height = row_height/3, units = "cm",res = 600)   #row_height/3  width = 20
}

p <- Heatmap(data,
             name = " ",                                                        # 图例名称
             col = col_fun,     # 聚类图颜色
             column_names_side = "top",                                        # 样本聚类名位置
             #             show_column_names = FALSE,                                       
             row_dend_side = "left",                                           # 样本聚类树杈位置
             #             show_row_dend = FALSE,
             row_names_gp = gpar(fontsize = 8, fontface = "plain"),            # 蛋白id样式(字体及大小)
             column_names_gp = gpar(fontsize = 10, fontface = "plain"),        # 样本名样式(字体及大小)
             width = unit(10, "cm"),              #每个单元格宽度，当样本名调整麻烦时，可增大width，也可减小 column_names_gp中fontsize数值                                         
             heatmap_legend_param = list(color_bar = "continuous",legend_direction="horizontal",  
                                         title_position = "topcenter",legend_width = unit(5, "cm")),    # 图例样式
             column_dend_height = unit(3, "cm"),                                                        # 样品树杈高度
             row_dend_width = unit(3, "cm"),                                                            # 蛋白树杈高度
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
############################cluster_sample.PNG###############################################
if (row_height < 11){
  pdf(file = "cluster_sample.pdf", width = pic_width/2.5, height = 6)                     
  png(filename = "cluster_sample.png", width = pic_width, height = 12, units = "cm",res = 600)   #row_height/3  
}else if(row_height < 15){
  pdf(file = "cluster_sample.pdf", width = pic_width/2.5, height = 8)                     
  png(filename = "cluster_sample.png", width = pic_width, height = 15, units = "cm",res = 600)   #row_height/3  
}else if (row_height < 32){
  pdf(file = "cluster_sample.pdf", width = pic_width/2.5, height = row_height/3)             
  png(filename = "cluster_sample.png", width = pic_width, height = row_height/1.45, units = "cm",res = 600)
}else if (row_height < 45){
  pdf(file = "cluster_sample.pdf", width = pic_width/2.5, height = row_height/4.5)             
  png(filename = "cluster_sample.png", width = pic_width, height = row_height/2.05, units = "cm",res = 600)
}else if (row_height < 65){
  pdf(file = "cluster_sample.pdf", width = pic_width/2.5, height = row_height/5)           
  png(filename = "cluster_sample.png", width = pic_width, height = row_height/2.25, units = "cm",res = 600)
}else{
  pdf(file = "cluster_sample.pdf", width = pic_width/2.5, height = row_height/6)                                 #row_height/6  width = 10
  png(filename = "cluster_sample.png", width = pic_width, height = row_height/3, units = "cm",res = 600)   #row_height/3  width = 20
}

p <- Heatmap(data,
             name = " ",                                                        # 图例名称
             col = col_fun,     # 聚类图颜色
             column_names_side = "top",                                        # 样本聚类名位置
             #             show_column_names = FALSE,                                       
             row_dend_side = "left",                                           # 样本聚类树杈位置
             #             show_row_dend = FALSE,
             row_names_gp = gpar(fontsize = 8, fontface = "plain"),            # 蛋白id样式(字体及大小)
             column_names_gp = gpar(fontsize = 10, fontface = "plain"),        # 样本名样式(字体及大小)
             width = unit(10, "cm"),                                            
             heatmap_legend_param = list(color_bar = "continuous",legend_direction="horizontal",  
                                         title_position = "topcenter",legend_width = unit(5, "cm")),    # 图例样式
             column_dend_height = unit(2, "cm"),                                                        # 样品树杈高度
             row_dend_width = unit(3, "cm"),                                                            # 蛋白树杈高度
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
names(list) <- "Metabolite"
write.csv(list, file = "cluster_list.txt", row.names = FALSE, quote = FALSE)

######################################################################################
############################CLUSTER1.png#####################################

if (row_height < 11){
  pdf(file = "cluster1.pdf", width = pic_width/2.5, height = 5)                     
  png(filename = "cluster1.png", width = pic_width, height = 9, units = "cm",res = 600)   #row_height/3  
}else if (row_height < 15){
  pdf(file = "cluster1.pdf", width = pic_width/2.5, height = 7)                     
  png(filename = "cluster1.png", width = pic_width, height = 12, units = "cm",res = 600)   #row_height/3  
}else if (row_height < 30){
  pdf(file = "cluster1.pdf", width = pic_width/2.5, height = row_height/3)             
  png(filename = "cluster1.png", width = pic_width, height = row_height/1.5, units = "cm",res = 600)
  #     修改unit宽度后，name超出画布
}else if (row_height < 45){
  pdf(file = "cluster1.pdf", width = pic_width/2.5, height = row_height/4.5)             
  png(filename = "cluster1.png", width = pic_width, height = row_height/2.25, units = "cm",res = 600)
}else if (row_height < 60){
  pdf(file = "cluster1.pdf", width = pic_width/2.5, height = row_height/5)           
  png(filename = "cluster1.png", width = pic_width, height = row_height/2.5, units = "cm",res = 600)
}else{
  pdf(file = "cluster1.pdf", width = pic_width/2.5, height = row_height/6)                                            #row_height/6  width = 10
  png(filename = "cluster1.png", width = pic_width, height = row_height/3, units = "cm",res = 600)   #row_height/3  width = 20
}
#png(filename = "cluster1.png", width = 12, height = 10, units = "cm", res = 300)  #height = 15
#pdf(file = "cluster1.pdf", width = 6, height = 4)				  #height = 6
p <- Heatmap(data,
             name = " ",
             col = col_fun,
             column_names_side = "top",
             show_row_dend = FALSE,                                            # 不显示蛋白树杈
             show_row_names = FALSE,                                           # 不显示蛋白id
             column_names_gp = gpar(fontsize = 10, fontface = "plain"),
             width = unit(10, "cm"),
             heatmap_legend_param = list(color_bar="continuous",legend_height=unit(4,"cm"),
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
############################CLUSTER1_sample.png#####################################

if (row_height < 11){
  pdf(file = "cluster1_sample.pdf", width = pic_width/2.5, height = 5)                     
  png(filename = "cluster1_sample.png", width = pic_width, height = 9, units = "cm",res = 600)   #row_height/3  
}else if (row_height < 15){
  pdf(file = "cluster1_sample.pdf", width = pic_width/2.5, height = 7)                     
  png(filename = "cluster1_sample.png", width = pic_width, height = 12, units = "cm",res = 600)   #row_height/3  
}else if (row_height < 30){
  pdf(file = "cluster1_sample.pdf", width = pic_width/2.5, height = row_height/3)             
  png(filename = "cluster1_sample.png", width = pic_width, height = row_height/1.5, units = "cm",res = 600)
  #     修改unit宽度后，name超出画布
}else if (row_height < 45){
  pdf(file = "cluster1_sample.pdf", width = pic_width/2.5, height = row_height/4.5)             
  png(filename = "cluster1_sample.png", width = pic_width, height = row_height/2.25, units = "cm",res = 600)
}else if (row_height < 60){
  pdf(file = "cluster1_sample.pdf", width = pic_width/2.5, height = row_height/4.5)           
  png(filename = "cluster1_sample.png", width = pic_width, height = row_height/2.25, units = "cm",res = 600)
}else{
  pdf(file = "cluster1_sample.pdf", width = pic_width/2.5, height = row_height/6)                                            #row_height/6  width = 10
  png(filename = "cluster1_sample.png", width = pic_width, height = row_height/3, units = "cm",res = 600)   #row_height/3  width = 20
}
#png(filename = "cluster1_sample.png", width = 12, height = 15, units = "cm", res = 300)  #height 与width偶尔需要调整 
#pdf(file = "cluster1_sample.pdf", width = 6, height = 6)				  #height 与width偶尔需要调整
p <- Heatmap(data,
             name = " ",
             col = col_fun,
             column_names_side = "top",
             show_row_dend = FALSE,                                            # 不显示蛋白树杈
             show_row_names = FALSE,                                           # 不显示蛋白id
             column_names_gp = gpar(fontsize = 10, fontface = "plain"),
             width = unit(10, "cm"),
             heatmap_legend_param = list(color_bar="continuous",legend_height=unit(4,"cm"),
                                         grid_width = unit(0.5, "cm")),
             column_dend_height = unit(2, "cm"),
             clustering_distance_rows = "euclidean",
             clustering_distance_columns = "euclidean",
             clustering_method_rows = "average",
             clustering_method_columns = "average"
             
            # cluster_columns = FALSE                                           #不对样品聚类
)
p
dev.off()
p
dev.off()



######################################################################################
############################CLUSTER_HAC.png########################################

png(filename = "cluster_HAC.png", width = 20, height = 18, units = "cm", res = 300)               #可调整画布大小调整标签
pdf(file = "cluster_HAC.pdf", width = 6, height = 6)          #可调整画布大小调整标签
data2 <- t(data)
dist_sample <- dist(data2)
model_hclust <- hclust(dist_sample, method = "average")

plot(model_hclust, main = "Hierarchical Clustering", xlab = "Samples", sub = "", cex.lab=1.2)
dev.off()
plot(model_hclust, main = "Hierarchical Clustering", xlab = "Samples", sub = "", cex.lab=1.2)
dev.off()