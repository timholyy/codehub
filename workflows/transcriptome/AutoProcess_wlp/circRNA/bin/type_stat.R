library(ggplot2)
cat("\n[Start] /YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA/bin/type_stat.R\n\n")
argv=commandArgs(TRUE)
if(length(argv)==0){
	cat("\nUSAGE: \n")
	cat("\tRscript $0 <type.df.txt> <outdir>\n\n")
	q()
	n

}
type_df=argv[1]
outdir=argv[2]
pdf=paste(outdir,"/circRNA_type.pdf",sep="")
png=paste(outdir,"/circRNA_type.png",sep="")

data=read.table(type_df)
head(data)
colnames(data)=c("Sample","Type","Count")

lim_max <- function(value){
        #Top2Digit=as.numeric(substr(value,1,2))
        if(value<11){
                print("[Warning]: Please contant @WangLingping check script\n")
                q()
                n
        }
        DigitCountTransConstant=nchar(round(value))-2
        #Max_Int=Top2Digit*10^DigitCountTransConstant

        for(g in c(3:6)){
                for(gg in c(5,10,20)){
                        if(g==3){
                                if(gg==10){
                                        next
                                }else if(gg==20){
                                        next
                                }
                        }else if (g==6){
                                if(gg==20){
                                        next
                                }
                        }
                        left=(g-1)*gg*10^DigitCountTransConstant
                        right=g*gg*10^DigitCountTransConstant
                         if((value>left)&&(value<=right)){
                                group=g
                                Internal=right/group
                                print(paste("value: ",value,sep=""))
                                print(paste("Scope: ",left,"-",right,sep=""))
                                print(paste(group,Internal,sep=";"))
                        }
                }

        }

        return(c(group,Internal))
}
        #calcute top2 digit
	x_max=max(tapply(data$Count,data$Sample,sum))

        internal=lim_max(x_max)[1]
        ylim_max=lim_max(x_max)[2]
        ybreaks=seq(0,ylim_max*internal,ylim_max)
        ylimits=c(0,ylim_max*internal)



q2 <- ggplot(data = data, aes(x = Sample, fill = Type, weight = Count)) + 
   # geom_bar(position = 'fill', width = 0.7) + 
    geom_bar(position = 'stack', width = 0.7) +
    scale_fill_brewer(palette = "Set2") + 
    theme_bw() +
    theme(axis.text.x = element_text(angle=90),legend.title = element_blank(), panel.border = element_blank(), panel.grid.major.x = element_blank()) +
    ylab('Count')
 q2 = q2+scale_y_continuous(breaks=ybreaks,limits=ylimits)
        #再加上坐标轴（无刻度、无标签）
        q2 = q2 + theme(axis.line = element_line(size=1, colour = "black"))   ## 再加上坐标轴（无刻度、无标签）
        #修改坐标轴刻度标签
        q2 = q2 + theme(axis.text = element_text(size = 13, color = "black", face = "bold"))

        #修改坐标轴标签
        q2 = q2 + theme(axis.title = element_text(size = 15, color = "black", face = "bold"))

        #对legend的内容做修改
        q2 = q2 + theme(legend.text= element_text(size=12, color="black",  vjust=0.5, hjust=0.5))

        #对legend的title做修改
        q2 = q2 + theme(legend.title= element_text(size=15, color="black", face = "bold", vjust=0.5, hjust=0.5))



ggsave(pdf,width=7,height=5)
ggsave(png,width=7,height=5)

