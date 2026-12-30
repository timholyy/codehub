#! /usr/bin/env Rscript
library("ggplot2")

arguments=commandArgs(TRUE)
directory=arguments[1]


df=read.table(paste(directory,"total.cov.txt",sep="/"),header=T,sep="\t")
colnames(df)=c("Sample","Depth","Base","Rate","Cumulative")
df=df[df$Depth < 50,]
p<-ggplot(df,aes(x=Depth,y=Rate)
)
p+geom_line(aes(col=Sample))+xlab("Sequencing Depth")+ylab("Fraction of bases (%)")+theme_light()

ggsave(paste(directory,"Sequencing_Depth_distribution.pdf",sep="/"),height=10,width=10)

p<-ggplot(df,aes(x=Depth,y=Cumulative)
)
p+geom_line(aes(col=Sample))+xlab("Sequencing Depth")+ylab("Cumulative Fraction of bases (%)")+theme_light()

ggsave(paste(directory,"Sequencing_Depth_Cumulative.pdf",sep="/"),height=10,width=10)

