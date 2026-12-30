library(ggplot2)
in_file <- commandArgs(TRUE)[1]
out_dir <- commandArgs(TRUE)[2]
df <- read.table(in_file, sep = "\t", header = T, 
                 stringsAsFactors = F, check.names = F)

#colnames(df) <- c("sample", "Description", "Number", "Pvalue")
df$sample <- factor(df$Sample, levels = unique(df$Sample))
df$AS_type <- factor(df$AS_type, levels = unique(rev(df$AS_type)))

df$num=(df$num)+1
ggplot(df,aes(AS_type,weight=log10(num),fill=Sample))+
	geom_bar()+
	coord_flip()+
	facet_wrap(~Sample)+
	labs(y="log10 (Number of AS)",x="AS Type",title="Statistics of AS Events")+
	theme(axis.line=element_line(size =0.5),
		panel.background=element_rect(fill = "transparent"),
		panel.grid=element_blank(),
		axis.title.x=element_text(size=16,face="bold"),
		axis.title.y=element_text(size=16,face="bold"),
		plot.title=element_text(size=17,face="bold"))
ggsave(paste(out_dir,"AS.summary.pdf",sep="/"), width = 10, height = 8)
ggsave(paste(out_dir,"AS.summary.png",sep="/"), width = 10, height = 8)


#df<-read.table("as.txt",header=T)
#df1<-melt(df,id.vars="catgory",value.name="value",variable.name="sampleID")
#ggplot(df1,aes(catgory,weight=value,fill=sampleID))+geom_bar()+coord_flip()+facet_wrap(~sampleID)+labs(y="Number of AS",x="AS category",title="Statistics of AS events")+theme(axis.line=element_line(size =0.5),panel.background=element_rect(fill = "transparent"),panel.grid=element_blank(),axis.title.x=element_text(size=16,face="bold"),axis.title.y=element_text(size=16,face="bold"),plot.title=element_text(size=17,face="bold"))
