#!/usr/bin/Rscript
args <- commandArgs(TRUE);
if (length(args) != 1) {
    print("Usage: Rscript DrawGO.R <input>");
    quit();
}
#library(Cairo)
#options(bitmapType='cairo')
infile<-args[1]

#pdf('GO.pdf', width=10, height=10);
library(ggplot2);
library(RColorBrewer);
library(grid);

df=read.table(infile, sep='\t',stringsAsFactors = FALSE)

colnames(df)=c('G0','GO_term','Freq','GO_type')
df$GO_type[which(df$GO_type=='biological_process')] <-'Biological Process'
df$GO_type[which(df$GO_type=='cellular_component')] <-'Cellular Component'
df$GO_type[which(df$GO_type=='molecular_function')] <-'Molecular Function'

df$GO_term=factor(df$GO_term, levels=rev(df$GO_term))
#colours=colorRampPalette(brewer.pal(9,"Set1"))(9)[c(1,3,2)]
colours = c("#4169E1","#FF0000", "#008000")
order1<-df[order(-df$Freq),]
order2<-order1[order(order1$GO_type),]
order2$GO_term<-factor(order2$GO_term,levels =order2$GO_term)
p<-ggplot(df,aes(x=GO_term,y=Freq,fill=GO_type)) + 
  scale_fill_manual(values=colours)+
  geom_bar(position="stack",stat="identity",width=0.8)+
  theme(panel.background=element_rect(fill=NA,colour="grey"), panel.grid.major =element_line(color='grey'), panel.grid.minor = element_blank(), panel.border=element_rect(fill='transparent',color='black'),axis.title=element_text(size=13), axis.text.x=element_text(color='black', size=8),axis.text.y=element_text(color='black', size=8)) +
  coord_flip()+labs(x='Function class', y='Number of Genes')+ ggtitle("GO classfication")+
  theme(legend.title=element_blank(), legend.text=element_text(angle=270),legend.key.width=unit(2, 'mm'), legend.key.height=unit(5, 'cm'),legend.text.align=0.5,plot.title=element_text(face='bold', size=15))+
  scale_x_discrete(limits = rev(levels(order2$GO_term)))+scale_y_continuous(limits=c(0,max(df$Freq)*1.2), trans='sqrt')+
  geom_text(aes(label=Freq), hjust=-0.5, vjust=0.5, size = 3)

ggsave("GO.png",p,dpi = 300,width=10,height=10)
ggsave("GO.pdf",p,dpi = 300,width=10,height=10)


#p
#dev.off()
#png('GO.png', height=10, width=10, units="in", res=150);
#print(p)
#dev.off()
