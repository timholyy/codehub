#library(ggplot2)
library(ggplot2)
in_file <- commandArgs(TRUE)[1]
out_dir <- commandArgs(TRUE)[2]
####read data####
e_df <-read.table(in_file,sep="\t",header=F,stringsAsFactors=F,check.names=F,skip=1,nrows=7,col.names=c("evalue","number"))
i_df <-read.table(in_file,sep="\t",header=F,stringsAsFactors=F,check.names=F,skip=9,col.names=c("identity","number"))
e_perc <-paste(round(e_df$number/sum(e_df$number)*100),"%",sep="")
i_perc <-paste(round(i_df$number/sum(i_df$number)*100),"%",sep="")
evalue <- e_df$evalue
identity <- i_df$identity

####evalue pie plot#### 
e_pie <- ggplot(e_df,aes(x="",y=e_df$number,fill=evalue))+
theme_bw()+
scale_y_discrete(breaks=round(e_df$number/2 + c(0,cumsum(e_df$number)[-length(e_df$number)])), labels=e_perc)+
geom_bar(stat="identity",width=1)+
coord_polar(theta="y")+
scale_fill_brewer(palette="Set3")+
#geom_text(aes(y = df$number/2 + c(0, cumsum(df$number)[-length(df$number)]), label = perc), size=5)+
#labs(x="",y="",title="NR evalue distribution")+
#	theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(),axis.ticks=element_blank(),panel.border=element_blank(),panel.background = element_blank(),title= element_text(size=16))
labs(x="",y="",title="NR evalue distribution")+
	theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(),axis.ticks=element_blank(),panel.border=element_blank(),title= element_text(size=16))


#theme(axis.ticks=element_blank(),panel.border=element_blank(),title= element_text(size=16))

####identity pie plot####
i_pie <- ggplot(i_df,aes(x="",y=i_df$number,fill=identity))+
theme_bw()+
scale_y_discrete(breaks=round(i_df$number/2 + c(0,cumsum(i_df$number)[-length(i_df$number)])), labels=i_perc)+
geom_bar(stat="identity",width=1)+
coord_polar(theta="y")+
scale_fill_brewer(palette="Set3")+
#geom_text(aes(y = df$number/2 + c(0, cumsum(df$number)[-length(df$number)]), label = perc), size=5)+
#labs(x="",y="",title="NR identity distribution")+
#	theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(),axis.ticks=element_blank(),panel.border=element_blank(),panel.background = element_blank(),title= element_text(size=16))
labs(x="",y="",title="NR identity distribution")+
	theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(),axis.ticks=element_blank(),panel.border=element_blank(),title= element_text(size=16))

#theme(axis.ticks=element_blank(),panel.border=element_blank(),title= element_text(size=16))

####save picture####
ggsave(plot = e_pie,filename = file.path(out_dir,"NR_evalue_distribution.pdf"), width = 10,height = 10)
ggsave(plot = i_pie,filename = file.path(out_dir,"NR_identity_distribution.pdf"), width = 10,height = 10)
ggsave(plot = e_pie,filename = file.path(out_dir,"NR_evalue_distribution.png"), width = 10,height = 10)
ggsave(plot = i_pie,filename = file.path(out_dir,"NR_identity_distribution.png"), width = 10,height = 10)
