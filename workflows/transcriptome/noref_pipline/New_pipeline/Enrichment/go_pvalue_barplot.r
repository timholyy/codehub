library("ggplot2")
arguments=commandArgs(TRUE)

in_file <- arguments[1]
out_dir <- arguments[2]

df<-read.table(in_file,sep="\t",header=T,quote="",comment.char = "")

cc<-df[df$Category=="CC",]
bp<-df[df$Category=="BP",]
mf<-df[df$Category=="MF",]

df<-rbind(cc[1:10,],mf[1:10,],bp[1:10,])

df<-df[!is.na(df$Category),]
#colnames(df)=c("level","discription","N","F","Pvalue")

df$Term=substring(df$Term,1,50)
df$Term=paste(df$GO.ID,df$Term,sep=" ")
df$Category <- factor(df$Category, levels = unique(df$Category))
df$Term <- factor(df$Term, levels = df$Term)
#plus<-max(df$count)*0.06
df$Pvalue <- sub("^< ","",df$Pvalue)


p<- ggplot(data = df) +
#  geom_text(aes(x=df$count+plus,y=df$Term,label=df$ratio))+
  geom_col(aes(x = Term, y =-log10(as.numeric(Pvalue)), fill = Category)) +
#  scale_x_continuous(limit=c(0,max(df$count)+0.2*max(df$count)),expand=c(0,0))+
  scale_color_brewer(type="seq",palette="Dark2")+
 # facet_grid(. ~ Category, scale = "free", space = "free") +
  theme( strip.text.y = element_text(angle = 0),axis.text.x=element_text(size=10,angle=80,hjust=1)) +
  ylab("-log10(P-value)")
ggsave(paste(out_dir,"GO_enrichment_pvalue_barplot.pdf",sep="/"), width = 10, height = 10)
ggsave(paste(out_dir,"GO_enrichment_pvalue_barplot.png",sep="/"), width = 10, height = 10)
