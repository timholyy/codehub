library("methylKit")
arguments=commandArgs(TRUE)
infile=arguments[1]
outdir=arguments[2]

df=read.table(infile,header=F,sep="\t",quote='')


file.list=as.list(as.vector(df[,3]))
group=unique(df[,2])

treat=c()
for(m in 1:(length(group))){
	xx=df[df[,2]==group[m],2]
	treat=c(treat,rep(m-1,length(xx)))
}

myobj=methRead(file.list,sample.id=as.list(as.vector(df[,1])),assembly="hg38",treatment=treat)
meth=unite(myobj, destrand=FALSE)
pdf(paste(outdir,"correlation.pdf",sep="/"))
getCorrelation(meth,plot=TRUE)
dev.off()

pdf(paste(outdir,"correlation_tree.pdf",sep="/"))
clusterSamples(meth, dist="correlation", method="ward", plot=TRUE)
dev.off()

png(paste(outdir,"correlation.png",sep="/"))
getCorrelation(meth,plot=TRUE)
dev.off()

png(paste(outdir,"correlation_tree.png",sep="/"))
clusterSamples(meth, dist="correlation", method="ward", plot=TRUE)
dev.off()

