#! /usr/bin/env Rscript
library("ggplot2")
library(tidyr)
arguments=commandArgs(TRUE)



file=arguments[1]
out_dir=arguments[2]
prefix=arguments[3]


df<-read.table(file,sep="\t",head=T)
df<-df[order(df$Total,decreasing =TRUE),]
if(nrow(df) < 20){df <- df[seq(1,nrow(df),1),]}else{df <- df[seq(1,20,1),]}
mtcarsNew <- df %>% gather(Regulation, Number, Up:Down)

q<-ggplot()+geom_bar(data=mtcarsNew,aes(family,Number,fill=Regulation),position = "stack",stat = "identity",width=0.5)+theme( axis.text.x = element_text( vjust =1, hjust = 1, angle = 60))+scale_fill_manual(values = c("#F8766D","#00BFC4"),breaks = c("Up","Down"))

ggsave(paste(out_dir,paste0(prefix,".TF.deg.stat.pdf"),sep="/"),width = 15, height = 10)
ggsave(paste(out_dir,paste0(prefix,".TF.deg.stat.png"),sep="/"),width = 15, height = 10)

