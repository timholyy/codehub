library(rjson)
library(ggplot2)
library(stringr)
library(reshape2)
Jsondata1<-fromJSON(file="1_seqsProcess/1.3_assemblyAndPrediction/1.3.3_nrGeneSet/gene_length.json")
for(i in 1:length(Jsondata1[[1]])){
 Jsondata1[[1]][i]<-str_split(Jsondata1[[1]],pattern="-")[[i]][2]
}
df<-data.frame(range=c(0,Jsondata1[[1]]),partial=c(0,Jsondata1[[2]][[2]]$data),complete=c(0,Jsondata1[[2]][[1]]$data))
#df<-data.frame(range=Jsondata1[[1]],partial=Jsondata1[[2]][[2]]$data,complete=Jsondata1[[2]][[1]]$data)
df1<-melt(df,name=range)
df1$range<-factor(df1$range,levels=df$range)


p<- ggplot(df1,aes(x=range,y=value,fill=variable),position=position_dodge(1))+
    geom_bar(stat="identity",position = position_stack(reverse = TRUE),width=1)+scale_y_continuous(expand = c(0,0))+
    scale_fill_manual(values = c("#05DAFF","#005BE3"))+theme_bw()+
    theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+xlab("")+ylab("")+guides(fill=guide_legend(title=NULL))
q<-ggplot_build(p)
#q[[1]][[1]]<-q[[1]][[1]][-1,][-nrow(df),]
q[[1]][[1]]$xmax<-q[[1]][[1]]$xmax-0.5
q[[1]][[1]]$xmin<-q[[1]][[1]]$xmin-0.5
pdf.options(reset = TRUE, onefile = FALSE)
pdf(file="1_seqsProcess/1.3_assemblyAndPrediction/1.3.3_nrGeneSet/gene_length.pdf")
q<-ggplot_gtable(q)
plot(q)
dev.off()
