#! /usr/bin/env Rscript
library("ggplot2")
arguments=commandArgs(TRUE)



file=arguments[1]
out_dir=arguments[2]
picture_title="KEGG Pathway Enrichment"
if(length(arguments)>2){
	pairwise=arguments[3]
	picture_title=paste(picture_title,pairwise,sep=" of ")
}

df<-read.table(file,header=T,sep="\t",quote="")
df$k<-as.numeric(df$k)
df$M<-as.numeric(df$M)
df$total<-as.numeric(df$total)
df$list<-as.numeric(df$list)
df$pvalue<-phyper(df$k-1,df$M, df$total-df$M,df$list , lower.tail=FALSE);
df$FDR <- p.adjust(df$pvalue,method="fdr");
df=df[order(df$pvalue),]
df=df[df$k > 0,]


out_df=df[,c("pathwayID","pathway","Level1","Level2","k","M","pvalue","FDR","gene")]
colnames(out_df)=c("pathwayID","Pathway","Level1","Level2","list","total","pvalue","FDR","gene");
write.table(out_df,paste(out_dir,"kegg_step2",sep="/"),sep="\t",quote=F,row.names = F)


if(nrow(out_df) < 20){out_df <- out_df[seq(1,nrow(out_df),1),]}else{out_df <- out_df[seq(1,20,1),]}
out_df$Pathway=factor(out_df$Pathway,levels=unique(out_df$Pathway))
out_df$rich=out_df$list / out_df$total
out_df$Number=out_df$list
q<-qplot(rich,Pathway,data=out_df,colour=FDR,size=Number,main=picture_title)+
	scale_colour_gradient(low="red",high="green",limits=c(0,1))+
	theme(panel.background=element_rect(fill="white",color="black"),panel.grid.major=element_line(color="grey80",linetype="dotted"))
ggsave(paste(out_dir,"KEGG.richfactor.pdf",sep="/"),width = 10, height = 10)
ggsave(paste(out_dir,"KEGG.richfactor.png",sep="/"))



