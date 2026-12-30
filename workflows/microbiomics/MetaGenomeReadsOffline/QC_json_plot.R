library(rjson)
library(ggplot2)
library(reshape2)
Jsondata1<-fromJSON(file="1_seqsProcess/1.1_dataQC/1.1.2_baseQuality/qc.json")
x=line1=line2=c()
sample<-rownames(summary(Jsondata1))[1]
for(i in 1:150){line1[i]=as.numeric(Jsondata1[[sample]][i][[1]]$line1);line2[i]=as.numeric(Jsondata1[[sample]][i][[1]]$line2);x[i]=i-1}
for(i in 151:300){line1[i]=as.numeric(Jsondata1[[sample]][i+1][[1]]$line1);line2[i]=as.numeric(Jsondata1[[sample]][i+1][[1]]$line2);x[i]=i-1}
plotbefore<-data.frame(x=x,before=line2,after=line2)
plot1<-melt(data=plotbefore,id="x")
p <-ggplot(plot1,aes(x=x,y=value,color=variable))+
    geom_line()+scale_color_manual(values=c("#ffc0c9","#00ffd2"))+
    theme_bw()+scale_y_continuous(limits = c(20, 45),breaks = seq(20,45,5))+
    scale_x_continuous(limits = c(0, 300),breaks = seq(0,300,50))+
    xlab("")+ylab("Q-score")+guides(color=guide_legend(title=NULL))+
    theme(plot.margin = margin(0.5,0.5,0.5,2.5, unit = "cm"),plot.title = element_text(hjust = 0.5))+
    geom_vline(xintercept=150)+ggtitle(paste0("baseQuality (",sample,")"))
pdf("img/baseQuality.pdf",width = 18,height = 6)
print(p)
dev.off()
system("gs -dSAFER -dBATCH -dNOPAUSE -r300 -sDEVICE=pngalpha -sOutputFile=img/baseQuality.png img/baseQuality.pdf")
system(paste0("cp ../2.1_quality_control/2.1.2_Fastp/",sample,"_base.png img/baseContent.png"))
system(paste0("cp ../2.1_quality_control/2.1.2_Fastp/",sample,"_error.png img/baseErrorRate.png"))