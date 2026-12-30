library(ggplot2)
in_file <- commandArgs(TRUE)[1]
out_dir <- commandArgs(TRUE)[2]


####read data####
df <-read.table(in_file, header=T, stringsAsFactors=F, check.names=F, sep="\t")
perc <-paste(round(df$Number/sum(df$Number)*100, 2), "%", sep="")
new_df <- data.frame(Number=rev(df$Number), Class_code=rev(df$Class_code))
new_df$Class_code = factor(new_df$Class_code, levels=as.character(new_df$Class_code)) 

#####plot#####
pie <- ggplot(new_df,aes(x="",y=Number, fill=Class_code))+
  theme_bw()+
  scale_y_continuous(breaks=round(df$Number/2 + c(0,cumsum(df$Number)[-length(df$Number)]), 2), labels=perc)+ 
  geom_bar(stat="identity",width=1)+
  coord_polar(theta="y")+
  scale_fill_brewer(palette="Set3")+
  labs(x="",y="",title="New Transcript Class Code Distribution")+
  theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(),axis.ticks=element_blank(),panel.border=element_blank(), title= element_text(size=16),axis.line = element_blank())

#####save#####
ggsave(plot = pie,filename = file.path(out_dir,"newTranscriptClassCodeDistribution.pdf"), width = 10,height = 10)
ggsave(plot = pie,filename = file.path(out_dir,"newTranscriptClassCodeDistribution.png"), width = 10,height = 10)
