#!/usr/bin/Rscript
argv=commandArgs(TRUE)

if(length(argv)==0){
  cat("USAGE:\n")
  cat("Rscript bar_diagram.R <input_file> <output_file_prefix> <horizonal>\n\n")
  q()
  n
}

#input_file=argv[1]
#output_file_prefix=argv[2]
#horizonal=argv[3]

library(ggplot2)

dt=read.table(argv[1],head=T,sep="\t")
dt=dt[order(-dt[,2]),]
dt[,1]=factor(as.character(dt[,1]),levels=as.character(dt[,1]))


q=ggplot(dt, aes(x = Family, y = Count))+ 
  #xlab("TF Family")+ylab("Count")+
  geom_bar(stat="identity", width=0.5, fill="steelblue") + 
  theme(panel.background = element_blank(),
        panel.border=element_rect(fill='transparent', color='black'),
        axis.text.x = element_text(angle=90, color = "black",vjust=0.5,hjust=1)) + 
  scale_y_continuous(expand = c(0.01,0.01))



if(length(argv)==3) {
	q=q+coord_flip() + theme(axis.text.x = element_text(angle=0, vjust=1,hjust=0.5))
}


ggsave(paste(argv[2],".pdf",sep=""),width=8,height=5)
ggsave(paste(argv[2],".png",sep=""),width=8,height=5)

