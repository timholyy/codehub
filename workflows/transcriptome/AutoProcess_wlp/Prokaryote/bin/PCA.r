argv <- commandArgs(TRUE)
if(length(argv)==0){
	cat("USAGE: \n")
	cat("\nRscript PCA.R <ReadsCount> <group.txt> <outdir>\n\n")
	quit()
	n

}
infile=argv[1]
samplefile<-argv[2]
outdir<-argv[3]

library("DESeq2")
library("ggplot2")

cts <-read.table(infile,header=T,row.names=1)
df <-read.table(infile,header=F,row.names=1,colClasses = "character")
df.names<-as.matrix(df[1,])
cts<-as.matrix(cts)
colnames(cts)=as.vector(df.names)
coldata=read.table(samplefile)
condition=data.frame(coldata)
condition$sample=coldata$V2
condition$condition=coldata$V1
rownames(condition)=coldata$V2
condition=condition[,c("sample","condition")]
condition=condition[colnames(cts),]
dds <- DESeqDataSetFromMatrix(countData = cts,colData = condition,design = ~ condition)
dds <- DESeq(dds)
rld<- rlogTransformation(dds, blind=TRUE)
pcaData <- plotPCA(rld, intgroup=c("condition", "sample"), returnData=TRUE)
percentVar <- round(100*attr(pcaData, "percentVar"))
pcaData$condition <- as.character(pcaData$condition)
pcaData$sample <- as.character(pcaData$sample)

range1=(max(pcaData[[1]])-min(pcaData[[1]]))
range2=(max(pcaData[[2]])-min(pcaData[[2]]))

xmin=min(pcaData[[1]])-0.1*(max(range1,range2))
xmax=max(pcaData[[1]])+0.1*(max(range1,range2))
ymin=min(pcaData[[2]])-0.1*(max(range1,range2))
ymax=max(pcaData[[2]])+0.1*(max(range1,range2))

ggplot(pcaData, aes(PC1, PC2, color=sample, shape=condition)) +
  geom_point(size=3) +
  xlab(paste0("PC1: ",percentVar[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar[2],"% variance")) + 
  coord_fixed()+xlim(xmin,xmax)+ylim(ymin,ymax)
ggsave(paste(outdir,"PCA.pdf",sep="/"))
ggsave(paste(outdir,"PCA.png",sep="/"))


