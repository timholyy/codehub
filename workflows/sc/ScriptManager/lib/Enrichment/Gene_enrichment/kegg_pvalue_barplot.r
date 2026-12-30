library("ggplot2")
arguments=commandArgs(TRUE)

in_file <- arguments[1]
out_dir <- arguments[2]

df<-read.table(in_file,sep="\t",header=T,quote="",comment.char = "")
df=df[1:30,]
df<-df[!is.na(df$Pathway),]
df=df[order(df$Level1),]
#colnames(df)=c("level","discription","N","F","Pvalue")
df$Category=df$Level1

df$Category <- factor(df$Category, levels = unique(df$Category))
df$Pathway <- factor(df$Pathway, levels = df$Pathway)
#plus<-max(df$count)*0.06
p<- ggplot(data = df) +
#  geom_text(aes(x=df$count+plus,y=df$Term,label=df$ratio))+
  geom_col(aes(x = Pathway, y = -log10(as.numeric(Pvalue)), fill = Category),width =0.8) +
#  scale_x_continuous(limit=c(0,max(df$count)+0.2*max(df$count)),expand=c(0,0))+
  scale_color_brewer(type="seq",palette="Dark2")+
 # facet_grid(. ~ Category, scale = "free", space = "free") +
  theme( strip.text.y = element_text(angle = 0),axis.text.x=element_text(size=10,angle=80,hjust=1)) +
  ylab("-log10(P-value)")
ggsave(paste(out_dir,"KEGG_enrichment_pvalue_barplot.pdf",sep="/"), width = 10, height = 10)
ggsave(paste(out_dir,"KEGG_enrichment_pvalue_barplot.png",sep="/"), width = 10, height = 10)

