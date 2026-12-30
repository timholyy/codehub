#要求：实心点，上调红色，下调绿色，无GO信息用黄色
library(openxlsx)
arg <- commandArgs(T)
file <- arg[1]
#anno <- arg[2]
path <- arg[2]
setwd(path)
#file <- "E:\\2017Project\\已完成-蛋白\\P180010-芽孢杆菌tmt-over\\附件3_蛋白质定量和差异分析列表.xlsx"
#anno <- "E:\\2017Project\\已完成-蛋白\\P180010-芽孢杆菌tmt-over\\ΔdegU_vs_WT\\Annotation.xlsx"
dif_all <- read.xlsx(file,sheet=1)
#dif_ann <- read.xlsx(anno,sheet=1)

logFC <- log2(dif_all[,ncol(dif_all)-1])
PValue <- -log10(dif_all[,ncol(dif_all)])
#cols<-as.factor((logFC >log2(1.2)| logFC<log2(0.8333)) & PValue > -log10(0.05))

colsu <- which(logFC >log2(1.2) & PValue > -log10(0.05))
colsd <- which(logFC <log2(1/1.2) & PValue > -log10(0.05))
#ProUnknow <- dif_ann$Protein.IDs[which(is.na(dif_ann$GO.annotations))]
#colsunk <- which(dif_all$Accession %in% ProUnknow)

cols <- vector()
cols[colsu] <- "#DC143C" #red
#cols[colsu] <- rgb(220,20,60,200,maxColorValue = 255)  #透明度
cols[colsd] <- "#008000" #green
#cols[colsd] <- rgb(0,128,0,200,maxColorValue = 255)  #透明度
#cols[colsunk] <- "#FFFF00" #yellow
#cols[colsunk] <- rgb(255,255,0,200,maxColorValue = 255)
cols[setdiff(seq(1,nrow(dif_all),1),union(colsu,colsd))] <- "#000000" #黑色
#cols[setdiff(seq(1,nrow(dif_all),1),union(colsu,colsd))] <- rgb(0,0,0,180,maxColorValue = 255)

xmax<-max(abs(logFC),na.rm=TRUE)
ymax<-max(PValue,na.rm=TRUE)

png(filename = "Volcano_Plot_A_vs_C.png",width = 36,height = 18,units ="cm",bg="white",res=300)
par(mar=c(6,8,5,8)+0.1,family="RMN",font.lab=2,cex.axis=0.8,cex.lab=1,font=2,cex=1)  
#plot(logFC,PValue,xlim=c(-xmax-1, xmax+1),xlab="log2 fold change", ylab="-log10 p-value",col=c("#000000","#FF0099FF")[cols],main="Volcano Plot")
plot(logFC,PValue,xlim=c(-xmax-1, xmax+1),xlab="log2 fold change", ylab="-log10 p-value",col=cols,main="Volcano Plot",pch=1)

abline(v=log2(1.2),lty=2,col="gray",lwd=2)
abline(v=log2(1/1.2),lty=2,col="gray",lwd=2)
abline(h=-log10(0.05),lty=2,col="gray",lwd=2)
mtext("P = 0.05",2,at=-log10(0.05),las=1,line=0.5,cex=1)
#legend(2.2,7.5,legend=c("Increased","Decreased","Unknown Function"),pch = 16,col = c("#DC143C","#008000","#FFFF00"),bty="n")
legend(2,5,legend=c("Increased","Decreased"),pch = 1,col = c("#DC143C","#008000"),bty="n")
dev.off()
