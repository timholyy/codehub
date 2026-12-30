library(ggplot2)
in_file <- commandArgs(TRUE)[1]
out_file <- commandArgs(TRUE)[2]

df <-read.table(in_file,sep="\t",header=T,stringsAsFactors=F,check.names=F,quote ="")
anno<-sapply(df$Locus, function(x){a=strsplit(x,split=" \\("); a[[1]][1]})
freq=as.data.frame(table(anno))
new_df= data.frame(Type=rev(freq$anno),Number=rev(freq$Freq))
new_df$Type=factor(new_df$Type,levels=as.character(new_df$Type))
perc <-paste(round(freq$Freq/sum(freq$Freq)*100,2),"%",sep="")

pie <- ggplot(new_df,aes(x="",y=Number,fill=Type))+
theme_bw()+
scale_y_continuous(breaks=round(freq$Freq/2 + c(0,cumsum(freq$Freq)[-length(freq$Freq)]),2), labels=perc)+
geom_bar(stat="identity",width=1)+
coord_polar(theta="y")+
scale_fill_brewer(palette="Set3")+
#geom_text(aes(y = (df$Num/2 + c(0, cumsum(df$Num)[-length(df$Num)])), label = perc), size=5)+
labs(x="",y="",title="Peak Distribution",fill="Type")+
theme(panel.grid.major = element_blank(),axis.ticks=element_blank(),panel.border=element_blank(),title= element_text(size=16),axis.line = element_blank())

ggsave(plot = pie,filename =out_file, width = 10,height = 10)
