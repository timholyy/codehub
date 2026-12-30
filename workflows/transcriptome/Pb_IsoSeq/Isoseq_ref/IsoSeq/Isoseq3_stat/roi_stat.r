library(ggplot2)

in_file <- commandArgs(TRUE)[1]
out_file <- commandArgs(TRUE)[2]

df <-read.table(in_file,sep="\t",header=T,stringsAsFactors=F,check.names=F)

if(colnames(df)[1] =="Quality"){
	color="chartreuse3"
}
if(colnames(df)[1] =="Read Length" ){
	color='steelblue3'
}
if(colnames(df)[1] =="Number of Passes" ){
        color='tan2'
}
p <- ggplot(df,aes(x=df[,1],y=Number))+
geom_bar(position="dodge",stat="identity",fill = color)+
theme_bw()+
labs(x=colnames(df)[1],y="Reads")+
theme(legend.position='none',axis.line=element_line(size=0.1,colour="black"),panel.grid.minor = element_blank())

ggsave(plot = p,filename =out_file, width = 6,height = 4.5)
