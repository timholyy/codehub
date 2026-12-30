#!/home/transcriptome/software/R/R-3.4.2/bin/Rscript
library(ggplot2)
qcfilename=commandArgs(TRUE)
data=read.table(qcfilename,sep="",skip=4,comment.char = "=",header=T)
names(data)<-c("Group","Total_bases","Tag_count","GD")
p<-ggplot(data,aes(Group,weight=Tag_count))+geom_bar()
p<-p+labs(title="Read Distribution")+xlab(NULL)+ylab("Tag_counts")+scale_x_discrete(limits=data$Group)
p<-p+theme(axis.text.x = element_text(size = 12, vjust = 1, hjust = 1, angle = 55))
p+theme(
  title=element_text(size=15,face="bold"),
  axis.text.y=element_text(size=12))
ggsave(file=paste(qcfilename,"png",sep="."))
ggsave(file=paste(qcfilename,"pdf",sep="."), width = 7.5, height = 6)
