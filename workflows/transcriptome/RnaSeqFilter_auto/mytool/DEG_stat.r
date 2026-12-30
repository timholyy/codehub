library("ggplot2")
library("reshape2")

argv <- commandArgs(TRUE)

in_file <- argv[1]
out_dir <- argv[2]

df=read.table(in_file,header=T,sep="\t")
df$group=paste(df[,1],df[,2], sep="_vs_")
mf=melt(df[,c(3,4,6)],id="group")
colnames(mf)=c("group","Type","Number")

p<- ggplot(data = mf,aes(group,Number,group=Type)) +
  geom_col(aes(fill=Type),position = "dodge") +
#  geom_bar(aes(fill=Type),stat="identity",position = "dodge") +
  geom_text(aes(x=mf$group,y=mf$Number,label=mf$Number),position=position_dodge(0.9),hjust=0.5,size=3)+
#  scale_x_continuous(limit=c(0,max(df$count)+0.2*max(df$count)),expand=c(0,0))+
#  scale_color_brewer(type="seq",palette="Dark2")+
#  facet_grid(. ~ level, scale = "free", space = "free") +
  theme_classic()+
  theme( axis.text.x = element_text( vjust =1, hjust = 1, angle = 60)) +
  ylab("Number of gene")+
  xlab("")
ggsave(paste(out_dir,"DEG_stat.png",sep="/"), width = 15, height = 10)
ggsave(paste(out_dir,"DEG_stat.pdf",sep="/"), width = 15, height = 10)
