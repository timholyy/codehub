library(ggplot2)

in_file <- commandArgs(TRUE)[1]
out_file <- commandArgs(TRUE)[2]

df <-read.table(in_file,sep="\t",header=T,stringsAsFactors=F,check.names=F)
df$Scale=df$Scale/1000000
df[df$Median_depth<1,"Median_depth"]=1
p <- ggplot(df,aes(x=Scale,y=log2(Median_depth)))+
geom_bar(position="dodge",stat="identity",fill ='cornflowerblue')+
#facet_wrap(~Chr,ncol=1)
facet_grid(Chr ~ .)+
scale_x_continuous(limits = c(0,max(df$Scale)))+
theme_bw()+
labs(x="Chromosome Scale(MB)",y="log2(Read Depth Median)")+
theme(panel.grid=element_blank(),legend.position='none',axis.line=element_line(size=0.1,colour="black"),strip.text.y = element_text(angle=0),panel.border=element_blank(),strip.background = element_rect(colour="NA", fill="NA"))

ggsave(plot = p,filename =out_file, width = 16,height = 12)
