if(length(commandArgs(T))==0){
  cat("USAGE:\n")
  cat(" $0 <lenstat> <samplename>\n\n")
  q()
  n
}

library("ggplot2")

file<-commandArgs(T)[1]
sample<-commandArgs(T)[2]
type<-commandArgs(T)[3]

df=read.table(file,sep="\t",header = T,row.names = NULL)
title=paste(sample,"(",type,")",sep="")

p=ggplot(df,aes(length))
p=p+geom_histogram(binwidth=500,fill=I("#005792"),color=I("white"))
p=p+scale_x_continuous(limits = c(0,30000),expand = expand_scale(mult=c(0,0),add=c(500,1500)))
p=p+scale_y_continuous(expand = expand_scale(mult=c(0,0),add=c(500,500)))
p=p+labs(x="Length",y="Count",title = title)
p=p+theme(
  panel.background=element_rect(fill="white",color="grey20",size=0.5),
  axis.ticks=element_line(color = "gray20"),
  panel.grid=element_blank(),
  axis.line=element_line(colour="gray20"),
  axis.title.x=element_text(size=12,face="bold",colour="gray20"),
  axis.title.y=element_text(size=12,face="bold",colour="gray20"),
  axis.text=element_text(size=12,colour="gray20"),
  axis.ticks.x=element_line(size=1),
  axis.ticks.y=element_line(size=1),
  legend.position = c(0.8,0.5),
  legend.key=element_blank(),
  legend.text=element_text(size=13,colour="gray20"),
  legend.title=element_blank(),
  plot.title = element_text(size=15,face="bold",hjust = 0.5))

output1<-paste(sample,type,"length.pdf",sep="_")
output2<-paste(sample,type,"length.png",sep="_")
ggsave(output1,p,dpi = 300,width=10,height=6)
ggsave(output2,p,dpi = 300,width=10,height=6)
