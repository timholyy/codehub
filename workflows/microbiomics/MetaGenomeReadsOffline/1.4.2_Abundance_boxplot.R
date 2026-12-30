library(rjson)
library(reshape2)
library(ggplot2)
data1<-fromJSON(file="1_seqsProcess/1.4_geneAbdCalculation/1.4.2_abdCalculation/boxplot.json")
method_a<-c(rownames(summary(data1)))
for(i in method_a){
    output=paste0("1_seqsProcess/1.4_geneAbdCalculation/1.4.2_abdCalculation/",i)
    num<-length(data1[[i]]$data)
    df<-data.frame(matrix(unlist(data1[[i]]$data),ncol=num))
    colnames(df)<-c(data1[[i]]$categories)
    plot1<-melt(df)
    pdf(paste0(output,"_boxplot.pdf"),width=8,height=6)
    p <-ggplot(data=plot1,aes(x=variable,y=value))+
        stat_boxplot(geom = "errorbar",width=0.6,color="#1759E8")+
        geom_boxplot(,color="#1759E8")+
        theme_bw()+xlab("")+ylab("")+theme(plot.title = element_text(hjust = 0.5))+
        ggtitle(paste0(i," Abundance Boxplot"))
    print(p)
    dev.off()
    cmd<-paste0("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=img/1.4.2_",i,"_boxplot.png 1_seqsProcess/1.4_geneAbdCalculation/1.4.2_abdCalculation/",i,"_boxplot.pdf")
    system(cmd)
}
