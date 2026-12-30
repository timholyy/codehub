library("ggplot2")
in_file <- commandArgs(TRUE)[1]
pairwise <- commandArgs(TRUE)[2]
out_file1 <- commandArgs(TRUE)[3]
out_file2 <- commandArgs(TRUE)[4]
df <- read.table(in_file,header=T,sep="\t",quote="")
df$FDR <- p.adjust(df$pvalue,method="fdr")
write.table(df[,c(seq(1,7,1),11,seq(8,10,1))], out_file2, sep = "\t", quote = F, row.names = F)
xx=df
if(nrow(df) < 20){df <- df[seq(1,nrow(df),1),]}else{df <- df[seq(1,20,1),]}
df$term=factor(df$Pathway,levels=unique(df$Pathway))
df$rich=df$Target_number / df$Total_number

q<-qplot(rich,Pathway,data=df,colour=FDR,size=Target_number,main=paste("KEGG Pathway Enrichment ",pairwise))+
	scale_colour_gradient(low="red",high="green",limits=c(0,1))+
	theme(panel.background=element_rect(fill="white",color="black"),panel.grid.major=element_line(color="grey80",linetype="dotted"))
ggsave(out_file1,width = 10, height = 10)
ggsave(paste(out_file1,"png",sep="."))


