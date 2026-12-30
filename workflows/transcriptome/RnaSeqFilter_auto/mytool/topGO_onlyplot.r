library("topGO")
library("ggplot2")
argv <- commandArgs(TRUE)

merge_table <- read.table(argv[1],header=T,sep="\t",quote="")
out_dir<-argv[2]
picture_title="GO Enrichment"

if(nrow(merge_table) < 20){out_df <- merge_table[seq(1,nrow(merge_table),1),]}else{out_df <- merge_table[seq(1,20,1),]}
out_df$Term=factor(out_df$Term,levels=unique(out_df$Term))
out_df$rich=out_df$List / out_df$Total
out_df$Number=out_df$List
q<-qplot(rich,Term,data=out_df,colour=FDR,size=Number,main=picture_title)+
	scale_colour_gradient(low="red",high="green",limits=c(0,1))+
	theme(panel.background=element_rect(fill="white",color="black"),panel.grid.major=element_line(color="grey80",linetype="dotted"))
ggsave(paste(out_dir,"GO.richfactor.pdf",sep="/"),width = 10, height = 10)
ggsave(paste(out_dir,"GO.richfactor.png",sep="/"))
