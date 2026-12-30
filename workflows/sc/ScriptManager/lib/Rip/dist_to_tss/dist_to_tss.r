library(ggplot2)
library(dplyr)

in_file <- commandArgs(TRUE)[1]
out_file <- commandArgs(TRUE)[2]

files=read.table(in_file,sep="\t",head=F)
stat=data.frame()
for(i in rownames(files)){
	sample=as.character(files[i,1])
	df <-read.table(as.character(files[i,2]),sep="\t",header=T,stringsAsFactors=F,check.names=F,quote ="")
	df[["interval"]] <- findInterval(df$Distance_To_TSS, c(-100000, -10000, -5000, -3000, -1000, 0, 1000, 3000, 5000, 10000, 100000))
	interval_stat <- data.frame(tally(group_by(df, interval)))
        total_stat=data.frame()
        for (j in seq(0,11)){
                if(length(interval_stat[interval_stat$interval==j,1])==0){
                        total_stat=rbind(total_stat, data.frame(interval=j,n=0))
                }else{  
                        total_stat=rbind(total_stat, interval_stat[interval_stat$interval==j,])
                }
        }
	total_stat=data.frame(Ratio=round(total_stat$n/sum(total_stat$n)*100,2),Distance=c(">100kb","10-100kb","5-10kb","3-5kb","1-3kb","0-1kb","0-1kb","1-3kb","3-5kb","5-10kb","10-100kb",">100kb"),Sample=rep(sample,12))
	total_stat[c(1:6),"Ratio"]=-total_stat[c(1:6),"Ratio"]
	stat=rbind(stat, total_stat)
}
stat$Distance=factor(stat$Distance,levels=c(">100kb","10-100kb","5-10kb","3-5kb","1-3kb","0-1kb"))
stat

pie <- ggplot(stat,aes(x=Sample,y=Ratio,fill=Distance))+
geom_bar(position="stack",stat="identity")+
geom_hline(yintercept =0)+
annotate('text',x=length(rownames(files))+1,y=sum(stat[c(1:6),"Ratio"])/2,label="Upstream",size=7)+
annotate('text',x=length(rownames(files))+1,y=sum(stat[c(7:12),"Ratio"])/2,label="Downstream",size=7)+
scale_x_discrete(limits=c(levels(stat$Sample),""))+
coord_flip()+
theme_bw()+
scale_y_continuous(breaks=seq(round(sum(stat[c(1:6),"Ratio"])/10)*10,round(sum(stat[c(7:12),"Ratio"])/10)*10,10), labels=c(seq(-round(sum(stat[c(1:6),"Ratio"])/10)*10,0,-10),seq(10,round(sum(stat[c(7:12),"Ratio"])/10)*10,10)))+
scale_fill_brewer(palette="Set3")+
labs(x="",y="Ratio (%)",fill="Distance to TSS")+
theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(),title= element_text(size=16),axis.line = element_blank(),axis.ticks.y = element_blank())

ggsave(plot = pie,filename =out_file, width = 12,height = 8)
