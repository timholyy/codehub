library(ggplot2)
in_file <- commandArgs(TRUE)[1]
out_dir <- commandArgs(TRUE)[2]

####read data####
df <-read.table(in_file,header=T,stringsAsFactors=F,check.names=F,col.names=c("col","number"))
flnc_noPolyA <- df$number[5]
flc <- df$number[3]
flnc_PolyA <- df$number[6]
nfl <- df$number[2]
#with5no3 <- df$number[1] - filtered - df$number[3]
#with5and3nopolyA <- df$number[2] - df$number[7]- with5no3
#with3andpolyAno5 <- df$number[4] - df$number[7]
#with3nopolyAand5 <- df$number[1] -filtered -df$number[2] - with3andpolyAno5
num <- c(nfl,flc,flnc_noPolyA,flnc_PolyA)
Class <- c("non full length","full length chimeric","full length non chimeric without PolyA","full length non chimeric with PolyA")

perc <-paste(num,paste(round(num/df$number[1]*100,1),"%",sep=""),sep=",")
new_df <- data.frame(num=num,Class=Class)
new_df$Class=factor(new_df$Class,levels=rev(new_df$Class)) 
#####plot#####
pie <- ggplot(new_df,aes(x="",y=num,fill=Class))+
theme_bw()+
scale_y_continuous(breaks=round(num/2 + c(0,cumsum(num)[-length(num)]),2), labels=perc)+ 
geom_bar(stat="identity",width=1)+
coord_polar(theta="y")+
scale_fill_brewer(palette="Set3")+
#geom_text(aes(y = num/2 + c(0, cumsum(num)[-length(num)]), label = perc), size=5)+
labs(x="",y="",title="Reads of Insert Classes")+
theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(),axis.ticks=element_blank(),axis.text.x=element_text(hjust =0,vjust=1),panel.border=element_blank(),title= element_text(size=16),axis.line = element_blank())

#####save#####
ggsave(plot = pie,filename = file.path(out_dir,"ROI_classification.png"), width = 10,height = 10)
ggsave(plot = pie,filename = file.path(out_dir,"ROI_classification.pdf"), width = 10,height = 10)





