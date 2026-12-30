library(ggplot2)
library(reshape2)
argv <- commandArgs(TRUE)
as_file<-argv[1]
outdir<-argv[2]

df=read.table(as_file,sep="\t",quote="",stringsAsFactors=F)
colnames(df)=df[1,]
df=df[-1,]
draw_df=melt(df,id.vars=c("Sample"))
colnames(draw_df)=c("Sample","site","Number")

draw_df$Number=as.numeric(draw_df$Number)
p=ggplot(draw_df,aes(x=site,y=Number,fill=Sample))

p+geom_col(position=position_dodge())+ylab("Number of genes")+xlab("polyA site")+theme_light()

ggsave(paste(outdir,"APA_summary.pdf",sep="/"),width=8,height=6)
ggsave(paste(outdir,"AS_summary.png",sep="/"))
