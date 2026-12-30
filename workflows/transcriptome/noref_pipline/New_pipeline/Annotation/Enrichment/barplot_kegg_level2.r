df=read.table("kegg.txt",header=T,stringsAsFactors = F,sep="\t",quote="")
df=df[df$count>0,]
df=df[df$level2 != "Overview",]
p+geom_text(aes(x=level2,y=count + 0.01*max(df$count),label=count),hjust = 0, nudge_x = 0.05,size=2)+geom_col(aes(fill=level1),width = 0.7)+ylim(0,max(df$count)*1.1)+coord_flip()+theme_light()+theme(legend.title=element_text(size=0))+ylab("Number of gene")+xlab("")
ggsave("KEGG_barplot_level2.pdf",width = 8,height = 7)


