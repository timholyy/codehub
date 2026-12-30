library(ggplot2)
library(reshape2)
argv <- commandArgs(TRUE)
in_file=argv[1]
out_dir=argv[2]

f <- function(x){
	ifelse((x[1]/x[2] > 1), "positive", "purifying")
}
df <- read.table(in_file,header = T,sep = "\t",row.names=1)
box_df=data.frame()
for (i in colnames(df)){
	string=df[df[,i]!="-",i]
	dN_dS=substr(string,regexpr("\\(", string)+1, regexpr("\\)", string)-1)
	list=strsplit(as.character(dN_dS), "/")
	dN=as.vector(unlist(lapply(list, function(x) as.numeric(x[1]))))
	dS=as.vector(unlist(lapply(list, function(x) as.numeric(x[2]))))
	df1=data.frame(dN=dN,dS=dS)
	df1=subset(df1,(df1$dN!=0 | df1$dS!=0) & df1$dN <99 & df1$dS < 99)
	df1$threshold <- apply(df1, 1, f)
	box_df=rbind(box_df, data.frame(species_pair=as.character(rep(i,length(df1$dN/df1$dS))),dN_dS=df1$dN/df1$dS))
	
	q <- ggplot(df1, aes(dS, dN, color = threshold)) +
	geom_point(alpha=0.7, size=0.5) +
	xlab("dS") + ylab("dN") +
	theme(legend.title = element_blank())
	ggsave(paste(out_dir,paste(i,"dN_dS_distribution","pdf",sep="."),sep="/"))
	ggsave(paste(out_dir,paste(i,"dN_dS_distribution","png",sep="."),sep="/"))
}

qplot(species_pair,dN_dS,data=box_df,geom="boxplot",fill=species_pair,xlab="",ylab="dN/dS")
ggsave(paste(out_dir,"boxplot.pdf",sep="/"), width = 7, height = 5)
ggsave(paste(out_dir,"boxplot.png",sep="/"))
