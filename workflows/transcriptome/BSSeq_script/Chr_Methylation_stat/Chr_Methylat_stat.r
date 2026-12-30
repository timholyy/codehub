library(ggplot2)
library(gridExtra)
library(reshape2)
argv <- commandArgs(TRUE)
#setwd(argv[1])
outdir=argv[1]
chr_list=read.table(argv[2],header=F, stringsAsFactors = F)
xx=read.table(paste(outdir,"10kb_methylate_rat_of_tatal_cover_C",sep="/"),header=F)
colnames(xx)=c("chr","bin","strand","value")
yy=read.table(paste(outdir,"10kb_methylate_rat_of_tatal_cover_C_context",sep="/"),header=F)
colnames(yy)=c("chr","bin","CpG","CHG","CHH")


for (chr in chr_list[,1]){
print(chr)
data1=xx[xx[,1]==chr,]
data2=yy[yy[,1]==chr,]
pdf(paste(outdir,"/",chr,"_mCX_density.pdf",sep=""),width=10,height=10)
p1<-ggplot(data=data1,aes(x=bin,y=value,color=strand))+geom_point()+theme(legend.position="none")+labs(x="",y="")
p2<-ggplot(data=data2,aes(x=bin,y=CpG))+geom_smooth(se=FALSE)+labs(title="mCpG/CpG",x="",y="")
p3<-ggplot(data=data2,aes(x=bin,y=CHG))+geom_smooth(se=FALSE,color="lightblue")+labs(title="mCHG/CHG",x="",y="")
p4<-ggplot(data=data2,aes(x=bin,y=CHH))+geom_smooth(se=FALSE,color="purple")+labs(title="mCHH/CHH",x="",y="")
grid.arrange(p1,p2,p3,p4, ncol=1, nrow=4,  heights=c(1,1,1,1))
dev.off()
}



cover_C=read.table(paste(outdir,"methylate_rat_of_tatal_cover_C",sep="/"),header=F)
cover_C=cover_C[cover_C[,1] %in% chr_list[,1],]
colnames(cover_C)=c("chr","CpG","CHG","CHH")
meth_chr_level=melt(cover_C,id=1)
colnames(meth_chr_level)=c("chr","type","value")
meth_chr_level$chr=factor( meth_chr_level$chr,levels=chr_list[,1])

ggplot(data=meth_chr_level,aes(chr,weight=value))+geom_bar(aes(fill=type),position = "dodge")+labs(y="Methylate CX %",x="Chromosome")+theme(axis.text.x=element_text(hjust=0.5,vjust=0.5,angle=90))
ggsave(paste(outdir,"CX_proportion_per_chrom.pdf",sep="/"))
averge_mC=read.table(paste(outdir,"average_methylate_level",sep="/"),header=F)
averge_mC=averge_mC[averge_mC[,1] %in% chr_list[,1],]
colnames(averge_mC)=c("chr","CpG","CHG","CHH")
meth_chr_average_level=melt(averge_mC,id=1)
colnames(meth_chr_average_level)=c("chr","type","value")
meth_chr_average_level$chr=factor( meth_chr_average_level$chr,levels=chr_list[,1])
ggplot(data=meth_chr_average_level,aes(chr,weight=value))+geom_bar(aes(fill=type),position = "dodge")+labs(y="Average Methylate level",x="Chromosome")+theme(axis.text.x=element_text(hjust=0.5,vjust=0.5,angle=90))
ggsave(paste(outdir,"CX_methlevel_per_chrom.pdf",sep="/"))
