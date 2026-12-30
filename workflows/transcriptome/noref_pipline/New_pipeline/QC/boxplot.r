library(ggplot2)
library("reshape2")
argv <- commandArgs(TRUE)
file=argv[1]
out_dir=argv[2]
#df <- read.table(file,header = F,sep = "\t")
if(length(argv)==3){
	type=argv[3]
}else{	type="RPKM" }

type="FPKM"
xx=read.table(file,header=F,row.names=1,check.names=F,sep="\t")
colnames(xx)=as.character(t(xx[1,]))
xx=subset(xx,rownames(xx)!=rownames(xx)[1])
xx1=matrix(as.numeric(as.matrix(xx)),nrow=nrow(xx))
colnames(xx1)=colnames(xx)
rownames(xx1)=rownames(xx)


df=data.frame(xx1,check.names=F)
df$Ensembl.ID=rownames(df)



df1 <- melt(df,id.vars="Ensembl.ID",value.name="fpkm",variable.name="sample")
qplot(sample,log10(fpkm),data=df1,geom="boxplot",fill=sample,xlab="",ylab=paste("log10(",type,")"))
ggsave(paste(out_dir,"boxplot.pdf",sep="/"), width = 7, height = 5)
ggsave(paste(out_dir,"boxplot.png",sep="/"),width=7,height=5)

