library(ggplot2)
argv <- commandArgs(TRUE)
file=argv[1]
outdir=argv[2]
xx=read.table(file,header=T,sep="\t")
xx=xx[-nrow(xx),]
xx$Type = factor(xx$Type)
width=length(xx$Type)*0.8
font_size=length(xx$Type)*0.2
q=ggplot(data=xx,aes(x=xx$Type,y=xx$Count))+
	geom_bar( stat = "identity",width = 0.5, position="dodge",fill="steelblue")+
	geom_text(label=paste(xx$Percent,"%",sep=""),y=xx$Count, vjust=-0.5,size=2.5)+
	labs(x="\nGenome Region",y="Variant Counts",title="variant Distribution\n")+
	theme_bw()+
	theme(plot.title = element_text(hjust = 0.5,lineheight=.8),panel.grid.major = element_blank(),panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1))
	
ggsave(paste(outdir,"funcElement.stat.pdf",sep="/"),width=12,height=7)
ggsave(paste(outdir,"funcElement.stat.png",sep="/"),width=12,height=7)
