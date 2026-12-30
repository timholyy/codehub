library(genomation)
library(GenomicRanges)
argv <- commandArgs(TRUE)
options(scipen=200)
gene.obj=readTranscriptFeatures(argv[1],remove.unusual=FALSE)
#gene.obj=readTranscriptFeatures(argv[1])


exon.df=as.data.frame(gene.obj$exons)
intron.df=as.data.frame(gene.obj$introns)
promoter.df=as.data.frame(gene.obj$promoters)

exon.df$start=exon.df$start-1
intron.df$start=intron.df$start-1
promoter.df$start=promoter.df$start-1
promoter.df$end[promoter.df$end<0]=0

write.table(exon.df,"exon.txt",quote=F,sep="\t",row.names=F,col.names=F)
write.table(intron.df,"intron.txt",quote=F,sep="\t",row.names=F,col.names=F)
write.table(promoter.df,"promoter.txt",quote=F,sep="\t",row.names=F,col.names=F)
