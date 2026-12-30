library(ggplot2)
library(reshape2)
library(scales)
argv <- commandArgs(TRUE)
input<-"1_seqsProcess/1.2_reads2TaxonAnno/1.2.1_TaxonAnnoByRead/taxAnnoStat_abs.tsv"
output<-"taxAnnoStat"
pic_width <-10
if(length(argv)>0){
  input<-argv[1]
 }
if(length(argv)>1){
  output <- argv[2]
}
if (length(argv) == 3){
  pic_width <- as.numeric(argv[3])
}
df=read.table(input,header = T,sep="\t",check.names = F)
df[,1]=factor(df[,1], levels = df[,1])


if((nrow(df)>30)&&((nrow(df)/4)+3>pic_width)){pic_width<-(nrow(df)/4)+3}

colnames(df)<- c("sampleID","domain","phylum","class","order","family","genus","species","unclassified")
col=c("#3A4892","#ED0000","#008B45","#631879","#00817F","#BA0020","#5F549A","#A10055")
df <- df[,c("sampleID","domain","phylum","class","order","family","genus","species","unclassified")]
me <- melt(df, id = "sampleID")
q <-ggplot(data = me, aes(x = sampleID, y = value/1000000)) + 
    geom_bar(stat= 'identity',width=.6,aes(fill=variable))+xlab("sampleID")+ylab("The Number of Taxa")+theme(legend.title=element_blank())+theme_bw()+
    theme(legend.text = element_text(size = 15,color="black"), legend.key = element_rect(size = 3),panel.grid = element_blank())+
    scale_fill_manual("",values = col,breaks=c("domain","phylum","class","order","family","genus","species","unclassified"))+
    theme(plot.title = element_text(hjust = 0.5),
    title=element_text(size=15,color="black"),
    axis.text.x=element_text(size=15,color="black"),
    axis.text.y=element_text(size=15,color="black"))+
    scale_y_continuous(labels = scales::dollar_format(prefix = "", suffix = "M"))
pdf(paste0(output, ".pdf"),width=pic_width)
print(q)
dev.off()
