library(ggplot2)
in_file <- commandArgs(TRUE)[1]
out_dir <- commandArgs(TRUE)[2]


####read data####
df <-read.table(in_file,header=T,stringsAsFactors=F,check.names=F,sep="\t",col.names=c("species","number"))
num <- c(df$number[1:7],sum(df$number[8:nrow(df)]))
perc <-paste(round(num/sum(df$number)*100,2),"%",sep="")
species <- c(df$species[1:7],"others")
new_df <- data.frame(num=rev(num),species=rev(species))
new_df$species=factor(new_df$species,levels=as.character(new_df$species)) 
#####plot#####
pie <- ggplot(new_df,aes(x="",y=num,fill=species))+
theme_bw()+
scale_y_continuous(breaks=round(num/2 + c(0,cumsum(num)[-length(num)]),2), labels=perc)+ 
geom_bar(stat="identity",width=1)+
coord_polar(theta="y")+
scale_fill_brewer(palette="Set3")+
labs(x="",y="",title="NR species distribution")+
theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(),axis.ticks=element_blank(),panel.border=element_blank(),axis.text=element_text(size=13),legend.text=element_text(size=14,face='italic'),title= element_text(size=16),axis.line = element_blank())

#####save#####
ggsave(plot = pie,filename = file.path(out_dir,"NR_species_distribution.pdf"), width = 10,height = 10)
ggsave(plot = pie,filename = file.path(out_dir,"NR_species_distribution.png"), width = 10,height = 10)
