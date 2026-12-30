library(ggplot2)
in_file <- commandArgs(TRUE)[1]
out_dir <- commandArgs(TRUE)[2]
####read data####
e_df <-read.table(in_file,sep="\t",header=F,stringsAsFactors=F,check.names=F,skip=1,nrows=7,col.names=c("evalue","number"))
i_df <-read.table(in_file,sep="\t",header=F,stringsAsFactors=F,check.names=F,skip=9,col.names=c("identity","number"))
e_perc <-paste(round(e_df$number/sum(e_df$number)*100,2),"%",sep="")
i_perc <-paste(round(i_df$number/sum(i_df$number)*100,2),"%",sep="")
e_df$evalue=factor(e_df$evalue,levels=as.character(rev(e_df$evalue)))
i_df$identity=factor(i_df$identity,levels=as.character(rev(i_df$identity)))
#e_df$number=rev(e_df$number)
#i_df$number=rev(i_df$number)


####evalue pie plot#### 
e_pie <- ggplot(e_df,aes(x="",y=e_df$number,fill=evalue))+
theme_bw()+
#scale_y_discrete(breaks=round(e_df$number/2 + c(0,cumsum(e_df$number)[-length(e_df$number)])), labels=e_perc)+
scale_y_continuous(breaks=round(e_df$number/2 + c(0,cumsum(e_df$number)[-length(e_df$number)]),2), labels=e_perc)+
geom_bar(stat="identity",width=1)+
coord_polar(theta="y")+
scale_fill_brewer(palette="Set3")+
labs(x="",y="",title="NR evalue distribution")+
theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(),axis.ticks=element_blank(),panel.border=element_blank(),axis.text=element_text(size=11),legend.text=element_text(size=11,face='italic'),title= element_text(size=16),axis.line = element_blank())



####identity pie plot####
i_pie <- ggplot(i_df,aes(x="",y=i_df$number,fill=identity))+
theme_bw()+
#scale_y_discrete(breaks=round(i_df$number/2 + c(0,cumsum(i_df$number)[-length(i_df$number)])), labels=i_perc)+
scale_y_continuous(breaks=round(i_df$number/2 + c(0,cumsum(i_df$number)[-length(i_df$number)]),2), labels=i_perc)+
geom_bar(stat="identity",width=1)+
coord_polar(theta="y")+
scale_fill_brewer(palette="Set3")+
labs(x="",y="",title="NR identity distribution")+
theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(),axis.ticks=element_blank(),panel.border=element_blank(),axis.text=element_text(size=13),legend.text=element_text(size=13,face='italic'),title= element_text(size=16),axis.line = element_blank())

####save picture####
ggsave(plot = e_pie,filename = file.path(out_dir,"NR_evalue_distribution.pdf"), width = 10,height = 10)
ggsave(plot = i_pie,filename = file.path(out_dir,"NR_identity_distribution.pdf"), width = 10,height = 10)
ggsave(plot = e_pie,filename = file.path(out_dir,"NR_evalue_distribution.png"), width = 10,height = 10)
ggsave(plot = i_pie,filename = file.path(out_dir,"NR_identity_distribution.png"), width = 10,height = 10)
