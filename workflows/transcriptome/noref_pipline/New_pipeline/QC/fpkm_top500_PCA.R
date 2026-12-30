argv <- commandArgs(TRUE)
#argv=c("ReadCount","group.txt","out")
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

cts <-read.table(infile,header=T,row.names=1)
df <-read.table(infile,header=F,row.names=1,nrow=2,colClasses = "character")
df.names<-as.matrix(df[1,])
cts<-as.matrix(cts)
colnames(cts)=as.vector(df.names)

coldata=read.table(samplefile)
colnames(coldata)=c("condition","sample")
rownames(coldata)=coldata$sample

cts=cts[,as.character(coldata[,"sample"])]


rv <- rowVars(cts)
# select the ntop genes by variance
select <- order(rv, decreasing=TRUE)[seq_len(min(500, length(cts)))]

# perform a PCA on the data in assay(x) for the selected genes
pca <- prcomp(t(cts[select,]))

# the contribution to the total variance for each component
percentVar <- pca$sdev^2 / sum( pca$sdev^2 )


# assembly the data for the plot
pcaData <- data.frame(PC1=pca$x[,1], PC2=pca$x[,2],PC3=pca$x[,3], group=coldata$condition,  name=colnames(cts))

attr(pcaData, "percentVar") <- percentVar[1:3]

#pcaData <- plotPCA(rld, intgroup=c("condition", "sample"), returnData=TRUE)




percentVar <- round(100*attr(pcaData, "percentVar"))
pcaData$condition <- as.character(pcaData$condition)
pcaData$sample <- as.character(pcaData$sample)


range1=(max(pcaData[[1]])-min(pcaData[[1]]))
range2=(max(pcaData[[2]])-min(pcaData[[2]]))

xmin=min(pcaData[[1]])-0.1*(max(range1,range2))
xmax=max(pcaData[[1]])+0.1*(max(range1,range2))
ymin=min(pcaData[[2]])-0.1*(max(range1,range2))
ymax=max(pcaData[[2]])+0.1*(max(range1,range2))

rownames(coldata)=coldata[,2]
for(i in c(1:length(levels(coldata[,1])))){
	rep=rownames(subset(coldata,coldata[,1]==levels(coldata[,1])[i]))
	#coldata[rep,"rep"]=paste(levels(coldata[,1])[i],c(1:length(rep)),sep="")
	coldata[rep,"rep"]=paste("rep",c(1:length(rep)),sep="")
}
	print(coldata)
	
pcaData[,"Replication"]=coldata[rownames(pcaData),"rep"]
data=pcaData[,c("group","name","Replication","PC1","PC2","PC3")]
write.table(data,paste(outdir,"PCA.txt",sep="/"),quote=F,col.names=T,row.names=F,sep="\t")

q=ggplot(pcaData, aes(PC1, PC2, color=group, shape=Replication)) +
  geom_point(size=3,alpha=0.5) +
  xlab(paste0("PC1: ",percentVar[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar[2],"% variance")) + 
  coord_fixed()+xlim(xmin,xmax)+ylim(ymin,ymax)+
  theme(axis.text = element_text(size = 13, color = "black", face = "bold"),
        axis.title = element_text(size = 15, color = "black", face = "bold"),
	legend.text= element_text(size=3, color="black", vjust=0.5, hjust=0.5),
	legend.title= element_text(size=5, color="black", face = "bold",vjust=0.5, hjust=0.5)
  )

ggsave(paste(outdir,"PCA.png",sep="/"))
ggsave(paste(outdir,"PCA.pdf",sep="/"))
