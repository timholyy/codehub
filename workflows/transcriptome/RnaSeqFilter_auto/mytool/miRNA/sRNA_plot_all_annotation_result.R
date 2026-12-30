library(ggplot2)

argv=commandArgs(TRUE)
#argv=c("all_annotation_summary_total.txt","composition_total")
if(length(argv)==0){
	cat("Rscript *R <*_annotation_summary_*.txt> <out_prefix>\n\n")
}

file=argv[1]
out=argv[2]
pdf=paste(out,".pdf",sep="")
png=paste(out,".png",sep="")

df=read.table(file,sep="\t",head=T,row.names=1)
names=t(read.table(file,sep="\t",nrow=1,row.names=1))

colnames(df)=names
names=colnames(df)

df=df[,(apply(df,2,sum)>2)]
names=colnames(df)


data=data.frame()
for (name in names){
	df_tmp=data.frame(Sample=rownames(df),Count=df[,name],Kind=rep(name,dim(df)[1]))
	data=rbind(data,df_tmp)
}

ggplot(data = data, aes(x = Sample, fill = Kind, weight = Count)) +
	geom_bar(position = 'fill', width = 0.7)  +
	scale_fill_brewer(palette = "Set3") +
	theme_bw() +
        theme(axis.text.x = element_text(angle=90),legend.title = element_blank(), panel.border = element_blank(), panel.grid.major.x = element_blank()) +
	ylab('percentage')
ggsave(pdf)
ggplot(data = data, aes(x = Sample, fill = Kind, weight = Count)) +
	geom_bar(position = 'fill', width = 0.7)  +
	scale_fill_brewer(palette = "Set3") +
	theme_bw() +
        theme(axis.text.x = element_text(angle=90),legend.title = element_blank(), panel.border = element_blank(), panel.grid.major.x = element_blank()) +
	ylab('percentage')
ggsave(png)
