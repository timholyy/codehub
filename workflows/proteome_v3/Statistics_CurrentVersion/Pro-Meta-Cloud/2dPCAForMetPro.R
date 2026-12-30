suppressMessages(library(dplyr))
#
#PCA绘图
# ******************************************************************************************
#颜色
colpalette <- c("#6495ED","#87CEEB","#0000CD","#63B8FF","#006400", 
            "#00FF7F","#9400D3","#FFAEB9","#8B5A2B","#FFFF00",
            "#2F4F4F","#BDB76B","#FF1493","#68838B","#FFE1FF",
            "#D15FEE","#8B2500","#BDB76B","#00FFFF","#A2CD5A",
            "#B0C4DE","#6495ED","#FFE4E1","#696969","#90EE90",
            "#000000","#FF7F50","#DC143C","#668B8B","#FFFACD",
            "#458B74","#B4EEB4","#FFE4E1","#708090","#54FF9F",
            "#6A5ACD","#90EE90","#4682B4","#CD6889","#8B2500",
            "#8B4513") %>% unique()
pca.plot <- function(pca.path, ploMN0, samDF, res.pca,filename){
  xy <- as.data.frame(dataEllipse(ploMN0[,1],ploMN0[,2],levels = 0.95,draw = FALSE))
  xmax <- ifelse(max(xy[,1])>=max(ploMN0[,1]), max(xy[,1]), max(ploMN0[,1]))
  ymax <- ifelse(max(xy[,2])>=max(ploMN0[,2]), max(xy[,2]), max(ploMN0[,2]))
  
  par(mar=c(12, 6, 4, 3)+0.1,font.lab=2,font.axis=1,cex.lab=1.5,cex.axis=1,las=2,xpd=TRUE) #family="RMN",
  png(filename = paste0(pca.path, "/Score Scatter Plot-",filename,".png"),width = 26,height = 22,units = "cm",res = 300)
  plot(ploMN0,main = "Scores (PCA)",
       xlab = paste0("t", "1", " (",as.character(round(res.pca[["eig"]][1,2],1)),"%)"),
       ylab = paste0("t", "2", " (",as.character(round(res.pca[["eig"]][2,2],1)),"%)"),
       xlim = c(-xmax,xmax),
       ylim = c(-ymax,ymax),
       col = colpalette[as.numeric(as.factor(samDF[,2]))],
       pch = as.numeric(as.factor(samDF[,2])) + ifelse(length(unique(as.numeric(as.factor(samDF[,2])))) > 6, 0, 14),
       cex = 1.2)
  abline(v = 0)
  abline(h = 0)
  dataEllipse(ploMN0[,1],ploMN0[,2],add=T,levels = 0.95,plot.points = F,col="black",lwd=1,center.pch=FALSE)
  legend("topright", legend = unique(as.character(as.factor(samDF[,2]))), col = unique(colpalette[as.numeric(as.factor(samDF[,2]))]), 
         pch = unique(as.numeric(as.factor(samDF[,2]))) + ifelse(length(unique(as.numeric(as.factor(samDF[,2])))) > 6, 0, 14))
  dev.off()
  pdf(file = paste0(pca.path, "/Score Scatter Plot-",filename,".pdf"),width = 12,height = 12)
  plot(ploMN0,main = "Scores (PCA)",
       xlab = paste0("t", "1", " (",as.character(round(res.pca[["eig"]][1,2],1)),"%)"),
       ylab = paste0("t", "2", " (",as.character(round(res.pca[["eig"]][2,2],1)),"%)"),
       xlim = c(-xmax,xmax),
       ylim = c(-ymax,ymax),
       col = colpalette[as.numeric(as.factor(samDF[,2]))],
       pch = as.numeric(as.factor(samDF[,2])) + ifelse(length(unique(as.numeric(as.factor(samDF[,2])))) > 6, 0, 14),
       cex = 1.2)
  abline(v = 0)
  abline(h = 0)
  dataEllipse(ploMN0[,1],ploMN0[,2],add=T,levels = 0.95,plot.points = F,col="black",lwd=1,center.pch=FALSE)
  legend("topright", legend = unique(as.character(as.factor(samDF[,2]))), col = unique(colpalette[as.numeric(as.factor(samDF[,2]))]), 
         pch = unique(as.numeric(as.factor(samDF[,2]))) + ifelse(length(unique(as.numeric(as.factor(samDF[,2])))) > 6, 0, 14))
  dev.off()
}


suppressMessages(library(FactoMineR))
suppressMessages(library(openxlsx))
suppressMessages(library(car))
args <- commandArgs(T)
path1<-as.character(args[1])
path<-paste0(path1,"/PCA")
setwd(path)
fname1<-c("PCA-Meta.xlsx","PCA-Other.xlsx")
for (kk in 1:2){
  fname<-fname1[kk]
data <-  read.xlsx(paste0(path,"/",fname),sheet = 1,startRow = 1,colNames = TRUE,rowNames = FALSE, detectDates = FALSE, skipEmptyRows = TRUE,skipEmptyCols = TRUE,rows = NULL, cols = NULL, check.names = FALSE,namedRegion = NULL, na.strings = "NA", fillMergedCells = FALSE)
data1<-data[-1,-1]
samples<-data.frame(colnames(data),as.character(data[1,]))
colnames(samples)<-c("samples","group")
samples<-samples[-1,]
for (i in 1:ncol(samples)){
samples[,i] <-samples[,i] %>%as.character()
}
rownames(samples)<-samples[,1]
#包含QC的PCA图
for (i in 1:ncol(data1)){
data1[,i] <-data1[,i] %>%as.numeric()
}
data1 <- log2(data1+1)

#data <- log2(temp.qc[,-1] + 1)
data1 <- na.omit(data1)
data_t <- data.frame(t(data1))
res.pca <- PCA(data_t, graph = FALSE)
ploMN0 <- as.matrix(res.pca[["ind"]]$coord)
samDF <- data.frame(name = rownames(data_t), group = samples[rownames(data_t), 2])
pca.path <-path
if(fname=="PCA-Meta.xlsx"){
filename<-"META"
}else{
filename<-"PRO"

}
pca.plot(pca.path, ploMN0, samDF, res.pca,filename)
}

file.copy(from=path,to=paste0(path1,"/报告及附件/"),recursive=TRUE)
