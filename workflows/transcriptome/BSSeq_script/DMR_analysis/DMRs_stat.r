library(ggplot2)
library(reshape2)

in_file <- commandArgs(TRUE)[1]
out_dir <- commandArgs(TRUE)[2]
contract <- commandArgs(TRUE)[3]


df=read.table(in_file,header=T,sep="\t")
data_hist=hist(df$length,breaks=seq(0,max(df$length)+20,20),xlim=c(0,1000))
#length distribute
p=ggplot() +xlim(c(0,1000))+
  geom_col(aes(x=data_hist$breaks[1:length(data_hist$breaks)-1],y=data_hist$density),fill=I("red"))+
  geom_density(aes(x=df$length))+
  ylab("Density of DMRs length")+
  xlab("DMR length")+
  labs(title=paste(contract,"DMR length distribution",sep=" "))+
  theme(plot.title = element_text(hjust=0.5),
          panel.background = element_blank(),
          panel.border = element_rect(fill=NA), 
          axis.line = element_line(colour = "black"))

ggsave(paste(out_dir,paste(contract,"dmrs_length_distribution.pdf",sep="."),sep="/"))

#violin plot
mean_meth=df[,c(6,7)]
colnames(mean_meth)=gsub("meanMethy_","",colnames(mean_meth))
mean_meth$id=rownames(mean_meth)
new_meth=melt(mean_meth,id="id")
colnames(new_meth)=c("id","group","ML")
p=ggplot(new_meth,aes(group,ML))+
 geom_violin(aes(fill=group),show.legend=F)+geom_boxplot(width=0.05,outlier.shape = NA)+
 xlab("group")+ylab("DMRs methylation level")+
   theme(plot.title = element_text(hjust=0.5),
          panel.background = element_blank(),
          panel.border = element_rect(fill=NA), 
          axis.line = element_line(colour = "black")
	  )

ggsave(paste(out_dir,paste(contract,"dmrs_methylation_level_violin.pdf",sep="."),sep="/"))
