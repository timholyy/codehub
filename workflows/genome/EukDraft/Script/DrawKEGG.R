#!/usr/bin/Rscript
args <- commandArgs(TRUE);
if (length(args) != 1) {
    print("Usage: Rscript DrawKEGG.R <input>");
    quit();
}
infile<-args[1]
#pdf('KEGG.pdf' ,width=10, height=10);
library(ggplot2);
library(RColorBrewer);
library(grid);
df=read.table(infile, sep='\t')
colnames(df) <- c("KEGG_type","KEGG_term","Freq")
df$KEGG_term=factor(df$KEGG_term, levels=rev(df$KEGG_term))
#colours=colorRampPalette(brewer.pal(9,"Set1"))(9)[1:8]
colours = c("#02B1e6", "#E81D22", "#F9BC15", "#8015f9", "#20e81d", "#e64602","#4169E1","#DA70D6")
order1<-df[order(df$Freq),]
order2<-order1[order(order1$KEGG_type,decreasing=T),]
order2$KEGG_term<-factor(order2$KEGG_term,levels =order2$KEGG_term)
p<-ggplot(order2,aes(x=KEGG_term,y=Freq,fill=KEGG_type)) + 
  scale_fill_manual(values=colours)+
  geom_bar(position="stack",stat="identity",width=0.8)+
  theme(panel.background=element_rect(fill=NA,colour="grey"), 
        panel.grid.major =element_line(color='grey'), panel.grid.minor = element_blank(),
        panel.border=element_rect(fill='transparent',color='black'),
        axis.title=element_text(size=20), 
        axis.text.x=element_text(color='black', size=12),
        axis.text.y=element_text(color='black', size=12)) +
  coord_flip()+labs(x='Function class', y='Number of Genes')+ggtitle("KEGG classfication")+guides(fill=guide_legend(ncol=2))+
  theme(legend.title=element_blank()
        ,legend.key.width = unit(3, "mm"),legend.key.height = unit(5, "cm"),legend.text=element_text(angle=270,size=10),legend.text.align=0.5,
        plot.title=element_text(color='black', size=20))+scale_x_discrete(limits = rev(levels(order2$Var1)))+scale_y_continuous(limits=c(0,max(df$Freq)*1.2), trans='sqrt')+
  geom_text(aes(label=Freq), hjust=-0.5, vjust=0.5, size = 3)

ggsave("KEGG.png",p,dpi = 300,width=10,height=10)
ggsave("KEGG.pdf",p,dpi = 300,width=10,height=10)



#p
#dev.off()
#library(Cairo)
#options(bitmapType='cairo')
#png('KEGG.png', height=10, width=10, units="in", res=150);
#print(p)
#dev.off()
