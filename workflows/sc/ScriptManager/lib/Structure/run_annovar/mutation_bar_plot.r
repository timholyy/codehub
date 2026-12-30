library(ggplot2)
argv <- commandArgs(TRUE)
file=argv[1]
out_prefix=argv[2]

df = read.table(file, header=T, sep="\t")
df = df[-nrow(df),]
df$Type = factor(df$Type)

width = length(df$Type)*0.8
font_size = length(df$Type)*0.2

q = ggplot(data=df, aes(x=df$Type,y=df$Count))+
	geom_bar( stat = "identity",width = 0.5, position="dodge",fill="steelblue")+
	geom_text(label=paste(df$Percent,"%",sep=""),y=df$Count, vjust=-0.5,size=2.5)+
	labs(x="\nMutation Type",y="Variants Counts",title="Exonic Variant Function\n")+
	theme_bw()+
	theme(plot.title = element_text(hjust = 0.5,lineheight=.8),panel.grid.major = element_blank(),panel.grid.minor = element_blank())
	
ggsave(paste(out_prefix,"_mutation.pdf",sep=""),width=12,height=7)
ggsave(paste(out_prefix,"_mutation.png",sep=""),width=12,height=7)
