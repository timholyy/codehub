#***********************************************volcano plot***************************************#
#Rscript 1带路径的volcano_plot.R 2文件夹路径
library(stringr)
Args <- commandArgs(T) 
path <- as.character(Args[1])
setwd(path)
windowsFonts( RMN=windowsFont("Times New Roman"))

data<-read.csv(file = "diff.csv",header=TRUE,sep=",")
Group <- read.table("groupname.txt",sep="\t",header=F,check.names=F)
#Groupname <- Group[1,1]
tab <- str_replace_all(Group[1,1],"\\s","")
tab <- str_split_fixed(tab,"_vs_",2)

logFC<-log2(data$FC)        #重命名ratio                                                               
PValue<-(-log10(data$Pvalue))       #重命名p_value                                                       
#cols<-as.factor((logFC >log2(2)| logFC<log2(0.5)) & PValue > -log10(0.05))
cols<-as.factor((logFC >log2(1.5)| logFC<log2(1/1.5)) & PValue > -log10(0.05))
png("VolcanoPlot.png",width =23, height =12,units ="cm",bg="white",res=300)
par(mar=c(6,8,5,8)+0.1,family="RMN",font.lab=2,cex.axis=0.8,cex.lab=1,font=2,cex=1)  
#GroupNum <- length(tab)


xmax<-max(abs(logFC))
ymax<-max(PValue)

par(mar=c(3,3,2,1), mgp=c(2,.7,0), tck=-.01)
plot(logFC,PValue,xlim=c(-xmax, xmax),xlab=paste("log2 Fold change (",tab[1],"/",tab[2],")",sep=""), ylab="-log10 p-value",col=c("#000000","#FF0099FF")[cols],main="Volcano Plot")

abline(v=log2(1.5),lty=2,col="gray")
abline(v=log2(1/1.5),lty=2,col="gray")
# abline(v=log2(2),lty=2,col="gray")
# abline(v=log2(1/2),lty=2,col="gray")
abline(h=-log10(0.05),lty=2,col="gray")

dev.off()

#######出pdf
# pdf(file="VolcanoPlot.pdf",width =11, height =6)
# par(mar=c(6,8,5,8)+0.1,family="Times",font.lab=2,cex.axis=0.8,cex.lab=1,font=2,cex=1)  

# xmax<-max(logFC)
# ymax<-max(PValue)

# par(mar=c(3,3,2,1), mgp=c(2,.7,0), tck=-.01)
# plot(logFC,PValue,xlim=c(-xmax-1, xmax+1),xlab="log2 fold change", ylab="-log10 p-value",col=c("#000000","#FF0099FF")[cols],main="Volcano Plot")

# abline(v=log2(1.5),lty=2,col="gray")
# abline(v=log2(1/1.5),lty=2,col="gray")
# abline(h=-log10(0.05),lty=2,col="gray")

# dev.off()
