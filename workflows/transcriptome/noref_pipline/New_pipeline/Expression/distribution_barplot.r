library("reshape2")
library("ggplot2")

argv <- commandArgs(TRUE)

in_file <- argv[1]
out_dir <- argv[2]

df<-read.table(in_file,header=T,sep="\t",quote="")
df1<-read.table(in_file,header=F,sep="\t",quote="")
colnames(df)=as.matrix(df1[1,])
melt.df<-melt(df,value.name="Type")
colnames(melt.df)=c("distribution","sample","number")
melt.df$distribution=factor(melt.df$distribution,levels=df$Type)

for(x in unique(melt.df$sample)){
	df=melt.df[melt.df$sample==x,]

	sum_sample=sum(df$number )
	percent_sample=paste(round(df$number*100/sum_sample,2),"%",sep="")
	p<- ggplot(data = df) +
	  geom_text(aes(x=df$distribution,y=df$number+max(df$number)/30,label=paste(df$number,percent_sample,sep="\n"),size=4))+
	  geom_col(aes(x = distribution,fill=I("lightblue"), y = number,size=4),width=0.5) +
	#  scale_x_continuous(limit=c(0,max(df$count)+0.2*max(df$count)),expand=c(0,0))+
	#  scale_color_brewer(type="seq",palette="Dark2")+
	#  facet_grid(. ~ level, scale = "free", space = "free") +
	#  theme(panel.background=element_rect(fill="white",color="black"),panel.grid.major=element_line(color="grey80",linetype="dotted"))+
	theme_bw()+
	  theme(legend.position = 'none', axis.text.x = element_text( vjust =1, hjust = 1, angle = 60,size=10)) +
	  ylab("Number")+
	  xlab("Expression level")

	 ggsave(paste(out_dir,paste(x,"fpkm_distribution.pdf",sep="."),sep="/"), width = 10, height = 10)
	 ggsave(paste(out_dir,paste(x,"fpkm_distribution.png",sep="."),sep="/"), width = 10, height = 10)


}

