library(ggplot2)

args<-commandArgs(TRUE)

df=data.frame(length=c('1-400','401-800','801-1200','1201-1600','1601-2000','2001-2400','2401-2800','2801-3200','3201-3600','3601-4000','>4000'),count=0)


df$length=factor(df$length,levels=df$length)

checkinfile=readLines(args[1])
if(length(checkinfile)>1){
gff=read.table(args[1],header=F,stringsAsFactors = F,sep="\t",quote='')
gff=subset(gff,V3=='gene')

sapply(ceiling(abs(gff[,5]-gff[,4])/400),function(x){x=ifelse(x>nrow(df)-1,nrow(df),x);df[x,2]<<-df[x,2]+1})}

#df
df$genelength=paste(df[,1],"(",df[,2],")")


ggplot(df,aes(length,count,fill=genelength))+geom_col()+
labs(labs(fill="genelength"),title="", x="", y="")+
#labs(labs(fill="length"),title="Gene length distribution", x="Gene length(bp)", y="Number of Gene")+
scale_fill_discrete(limits=df$genelength)+
theme()+theme(axis.text.x = element_text(angle=30,vjust=1,hjust=1,size=10))
ggsave(paste(args[2],".pdf",sep = ""),width=8,height = 6)
ggsave(paste(args[2],".png",sep = ""),width=8,height = 6)

