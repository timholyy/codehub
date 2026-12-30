arg <- commandArgs(T) #
path <- arg[1] 
# path<- ("E:\\1\\cor") #
setwd(path)  #当前文件夹路径

library(RColorBrewer)
library(corrplot)
library(psych)
windowsFonts(RMN=windowsFont("Times New Roman"))

col1 <- colorRampPalette(c("#7F0000","red","#FF7F00","yellow","white","cyan", "#007FFF", "blue","#00007F"))   # 9色调色板
#dir.create(path) 

Data <- read.table("1.txt",sep="\t",header=T,check.names=F,row.names = 1,quote ="")
#Data[Data==0] <- NA

#标准化1.txt已经标准化为cluster.txt 采用cluster.txt
# for(i in 1:length(ClusterData[,1])){
  #ClusterData[i,] <- as.numeric(ClusterData[i,])
  # ClusterData[i,] <- (ClusterData[i,] - mean(as.numeric(ClusterData[i,]),na.rm=TRUE))/sd(ClusterData[i,],na.rm=TRUE)
# }
#2018.09.12开始更新为log2标准化（之前的项目如果有售后保持一致用z-score标准化）
if(nrow(Data) > 4){
LogData <- log2(Data+1)
Cor <-cor(t(LogData), use ="na.or.complete",method="pearson")
#Pvalue<-corr.test(t(LogData),adjust="fdr")$p
CorData <- cbind(colnames(Cor),Cor)

write.table(CorData,file=paste(path,"Correlation.csv",sep=""),sep=",",na=" ",row.names=FALSE, col.names = TRUE)     # 输出指定到文件夹
#Cor[which(Pvalue>=0.05)] <-0   
res1 <- cor.mtest(t(LogData), conf.level = 0.95)  #可设置置信区间 下文p.mat = res1$p

if (nrow(CorData) < 16){
  tiff(filename = paste(path,"CorrPlot.tiff",sep=""),width = 20,height = 20,units ="cm",compression="lzw",bg="white",res=300)
  par(mar=c(1, 0, 3, 3)+0.1,family="RMN",font.lab=2,font.axis=1,cex.lab=1,cex.axis=1)
  corrplot(Cor,type="lower",method="circle",order="hclust",col = col1(10),tl.cex=0.8,cl.cex = 0.8,tl.srt=45,tl.col="black",p.mat = res1$p,sig.level = 0.05,insig = "blank")  
}else if (nrow(CorData) < 23){
  tiff(filename = paste(path,"CorrPlot.tiff",sep=""),width = 20,height = 20,units ="cm",compression="lzw",bg="white",res=300)
  par(mar=c(1, 0, 3, 3)+0.1,family="RMN",font.lab=2,font.axis=1,cex.lab=1,cex.axis=1)
  corrplot(Cor,type="lower",method="circle",order="hclust",col = col1(10),tl.cex=0.8,cl.cex = 0.8,tl.srt=45,tl.col="black",p.mat = res1$p,sig.level = 0.05,insig = "blank") 
}else if (nrow(CorData) < 40){
  tiff(filename = paste(path,"CorrPlot.tiff",sep=""),width = 27,height = 27,units ="cm",compression="lzw",bg="white",res=300)
  par(mar=c(1, 0, 3, 3)+0.1,family="RMN",font.lab=2,font.axis=1,cex.lab=1,cex.axis=1)
  corrplot(Cor,type="lower",method="circle",order="hclust",col = col1(10),tl.cex=0.8,cl.cex = 1,tl.srt=45,tl.col="black",p.mat = res1$p,sig.level = 0.05,insig = "blank")  
}else if (nrow(CorData) < 67){
  tiff(filename = paste(path,"CorrPlot.tiff",sep=""),width = 30,height = 31,units ="cm",compression="lzw",bg="white",res=300)
  par(mar=c(1, 0, 3, 3)+0.1,family="RMN",font.lab=2,font.axis=1,cex.lab=1,cex.axis=1)
  corrplot(Cor,type="lower",method="circle",order="hclust",col = col1(10),tl.cex=0.7,cl.cex = 1.2,tl.srt=45,tl.col="black",p.mat = res1$p,sig.level = 0.05,insig = "blank")  
}else if(nrow(CorData) < 100){
  tiff(filename = paste(path,"CorrPlot.tiff",sep=""),width = 50,height = 53,units ="cm",compression="lzw",bg="white",res=300)
  par(mar=c(3, 0, 3, 3)+0.1,family="RMN",font.lab=2,font.axis=1,cex.lab=1,cex.axis=1)
  corrplot(Cor,type="lower",method="circle",order="hclust",col = col1(10),tl.cex=0.9,cl.cex = 1.6,tl.srt=45,tl.col="black",p.mat = res1$p,sig.level = 0.05,insig = "blank") 
}else if(nrow(CorData) < 120) {
  tiff(filename = paste(path,"CorrPlot.tiff",sep=""),width = 75,height = 80,units ="cm",compression="lzw",bg="white",res=300)
  par(mar=c(3, 0, 3, 3)+0.1,family="RMN",font.lab=2,font.axis=1,cex.lab=1,cex.axis=1)
  corrplot(Cor,type="lower",method="circle",order="hclust",col = col1(10),tl.cex=1,cl.cex = 2,tl.srt=45,tl.col="black",p.mat = res1$p,sig.level = 0.05,insig = "blank") 
}else if(nrow(CorData) < 190) {
  tiff(filename = paste(path,"CorrPlot.tiff",sep=""),width = 85,height = 90,units ="cm",compression="lzw",bg="white",res=300)
  par(mar=c(3, 0, 3, 3)+0.1,family="RMN",font.lab=2,font.axis=1,cex.lab=1,cex.axis=1)
  corrplot(Cor,type="lower",method="circle",order="hclust",col = col1(10),tl.cex=1,cl.cex = 2.3,tl.srt=45,tl.col="black",p.mat = res1$p,sig.level = 0.05,insig = "blank") 
}else{
  tiff(filename = paste(path,"CorrPlot.tiff",sep=""),width = 100,height = 105,units ="cm",compression="lzw",bg="white",res=300)
  par(mar=c(3, 0, 3, 3)+0.1,family="RMN",font.lab=2,font.axis=1,cex.lab=1,cex.axis=1)
  corrplot(Cor,type="lower",method="circle",order="hclust",col = col1(10),tl.cex=0.9,cl.cex = 2.6,tl.srt=45,tl.col="black",p.mat = res1$p,sig.level = 0.05,insig = "blank") 
}

dev.off()   #32
}else{
cat("", file= "差异物过少无相关性图.txt", append = TRUE)
}
