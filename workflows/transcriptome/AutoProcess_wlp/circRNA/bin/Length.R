Args=c("vvi.circRNA_Length.txt","vvi")
cat("\n[Start] /YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA/bin/Length.R\n\n")
Args=commandArgs(TRUE)
if(length(Args)==0){
	cat("\nUSAGE:\n")
	cat("\n\tRscript Length.R <vvi.circRNA_Length.txt> <vvi>\n\n")
	q()
	n
}

length=Args[1]
pdfout=paste(Args[2],".Length.pdf",sep="")
pngout=paste(Args[2],".Length.png",sep="")

library(ggplot2)
lens=read.table(length,head=T)

colnames(lens)=c("Sample","Name","Length")
lens[,"Sample"]=factor(lens[,"Sample"])

q1=ggplot(lens)+ geom_density(aes(fill=Sample,x=log10(Length)),alpha=0.3)+xlab("log10 (Length(nt) )")+ylab("Density")
#再加上坐标轴（无刻度、无标签）
q1 = q1 + theme(axis.line = element_line(size=1, colour = "black"))   ## 再加上坐标轴（无刻度、无标签）
#修改坐标轴刻度标签
q1 = q1 + theme(axis.text = element_text(size = 13, color = "black", face = "bold"))

#修改坐标轴标签
q1 = q1 + theme(axis.title = element_text(size = 15, color = "black", face = "bold"))

#对legend的内容做修改
q1 = q1 + theme(legend.text= element_text(size=12, color="black",  vjust=0.5, hjust=0.5))

#对legend的title做修改
q1 = q1 + theme(legend.title= element_text(size=15, color="black", face = "bold", vjust=0.5, hjust=0.5))

q1
ggsave(pdfout,width=7,height=5)
ggsave(pngout,width=7,height=5)

