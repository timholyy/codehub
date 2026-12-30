#!/usr/bin/Rscript
library(ggplot2)
in_file <- commandArgs(TRUE)[1]
out_dir <- commandArgs(TRUE)[3]
sample_file <- commandArgs(TRUE)[2]
xx=read.table(in_file,header=T,check.names=F,row.names=1,sep="\t")
p=prcomp(xx, scale=T)
p$rotation
data.xx=as.data.frame(p$rotation)
group=read.table(sample_file)
data.xx=data.xx[as.character(group[,2]),]
data.xx$group=as.character(group[,1])
data.xx$sample=as.character(group[,2])
s.p=summary(p)
xl <- paste("PC1(" ,as.character(round(s.p$importance[2,1] * 100, 2)), "%)",sep = "")
yl <- paste("PC2(" ,as.character(round(s.p$importance[2,2] * 100, 2)), "%)",sep = "")

rownames(group)=group[,2]
for(i in c(1:length(levels(group[,1])))){
	rep=rownames(subset(group,group[,1]==levels(group[,1])[i]))
	#group[rep,"rep"]=paste(levels(group[,1])[i],c(1:length(rep)),sep="")
	group[rep,"rep"]=paste("rep",c(1:length(rep)),sep="")
}
	print(group)
	
data.xx[,"shape"]=group[rownames(data.xx),"rep"]

#data.xx[,"shape"]=rep(paste("Rep",c(1:(length(group[,1])/length(levels((group[,1]))))),sep=""),length(levels((group[,1]))))
ggplot(data.xx, aes(PC1, PC2, colour = group,shape=shape )) +
       geom_point(size = 2.25) +
       geom_hline(data = pca, yintercept = 0, linetype = "dashed", colour = "black", size = 0.25) +
       geom_vline(data = pca, xintercept = 0, linetype = "dashed", colour = "black", size = 0.25) +
       theme_bw() +
       theme(plot.title=element_text(hjust=0.5),panel.grid.major = element_blank()) +
       labs(title = "PCA", x = xl, y = yl)

ggsave(paste(out_dir,"PCA.pdf",sep="/"), width = 7.5, height = 6)
ggsave(paste(out_dir,"PCA.png",sep="/"), width = 7.5, height = 6)
