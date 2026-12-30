args <- commandArgs(T)
path <- as.character(args[1])
setwd(path)
library(openxlsx)
samples<-read.table('samples.txt',header = FALSE,sep = '\t',fill = TRUE,quote = "",check.names = TRUE,stringsAsFactors = FALSE)
data <- read.xlsx(paste0(path,"质谱鉴定和定量结果/附件1_蛋白质鉴定列表.xlsx"), rowNames = T,colNames=T,check.names = F)
data <- data[,colnames(data) %in% samples$V2]
data.t  <- as.data.frame(t(data)) ##
# newname <- read.xlsx("newname.xlsx", rowNames = F, colNames=T,check.names = F)
# colnames(newname) <- c("name", "group")
# data.t <- data.t[newname$name,]
data.t$group <- samples$V3
data.t.pca  <- data.t[,!colnames(data.t) %in% c('group')]
data.t.pca[is.na(data.t.pca)] <- 0  #########

com1 <- prcomp(data.t.pca,center = TRUE,scale = TRUE)

#提取PC score；
df1<-com1$x
tail(df1)
df1<-data.frame(df1, group=data.t$group)
head(df1)
#提取主成分的方差贡献率，生成坐标轴标题；
summ<-summary(com1)
xlab<-paste0("PC1(",round(summ$importance[2,1]*100,2),"%)")
ylab<-paste0("PC2(",round(summ$importance[2,2]*100,2),"%)")
zlab<-paste0("PC3(",round(summ$importance[2,3]*100,2),"%)")

library(plotly)  ###可以旋转的3D-PCA图
colpalette <- c("#1d953f", "#102b6a", "#c77eb5", "#ffce7b", "#2585a6", "purple", "#e0861a", 
                "#d71345", "#6b473c", "#78a355", "#fdb933", "#5e7c85", "#411445", "#c37e00",
                "#bed742", "#009ad6", "#9d9087", "#aa2116", "#225a1f", "#f3715c", "#7bbfea", 
                "#dbce8f", "#f8aba6", "#778899", "#2F4F4F", "#2E8B57", "#8B6969", "#EE2C2C", 
                "#6495ED", "#87CEEB", "#0000CD", "#63B8FF", "#006400", "#00FF7F", "#9400D3", 
                "#FFAEB9", "#8B5A2B", "#FFFF00", "#BDB76B", "#FF1493")

len <- length(unique(samples$V3))
p <- plot_ly(df1, x = ~PC1, y = ~PC2, z = ~PC3) %>%
  add_markers(color = ~group, colors = colpalette[1:len]) %>%
  layout(scene = list(xaxis = list(title = "PC1"),
                      yaxis = list(title = "PC2"),
                      zaxis = list(title = "PC3")))
p
