#!/usr/bin/Rscript
library(ggplot2)
argv <- commandArgs(TRUE)
#argv=c("files",".")
#Volcano_file <- argv[2]
#MA_file <- argv[3]
if(length(argv)<2){
	cat("\nUSAGE:\n\tRscript /home/R05/script/V_MA_miRNA.R files directory\n")
	quit()
	n
}

#setwd("D:/Documents and Settings/Administrator/Desktop/mywork/circleRNA/Result/½á¹û/6_DEGs")
#in_file="exp.txt.A_vs_B.DESeq.DE_results"
file_data=read.table(argv[1],head=F)
dir=argv[2]
plot=c()
for( i in rownames(file_data)){
	in_file=paste(dir,"/",as.character(file_data[i,2]),sep="")
	V_out=paste(dir,"/",as.character(file_data[i,1]),".Volcano",sep="")
	MA_out=paste(dir,"/",as.character(file_data[i,1]),".MA",sep="")
	control_group=unlist(strsplit(as.character(file_data[i,1]),"_vs_"))[1]
	case_group=unlist(strsplit(as.character(file_data[i,1]),"_vs_"))[2]
	#Up=paste("Up-Regulation of ",case_group,sep=" ")
	#Down=paste("Down-Regulation of ",case_group,sep=" ")
	#legend_text=paste("Case:    ",case_group,'\n',"Control: ",control_group,"\n",sep="")
	legend_text=paste("     Control: ",control_group,"\n","     Case:    ",case_group,'\n',sep="")
	df <- read.table(in_file, sep = "\t",stringsAsFactors = F, quote = "", header = T)
	miR <- df[,1]
	df <- df[, -1]
	df=subset(df,baseMean>0)
	f <- function(x){
	    #ifelse((((x[5] > 1) || (x[5] < -1)) && (x[6] < 0.05)), "DE circRNA", "No Diff")
		if(x[6]<0.05){
			if(abs(x[5])>1){
				if(x[5]>1){
					return("Up-Regulation")
				}else{
					return("Down-Regulation")
				}
			}else{
				return("NoDiff")
			}
		}else{
			return("NoDiff")
		}
	}
	df$threshold <- apply(df, 1, f)
	max_min=subset(df,!grepl("Inf",log2FoldChange))
	max_min=subset(max_min,!is.na(log2FoldChange))
	df[rownames(subset(df,log2FoldChange=="Inf")),"log2FoldChange"]=max(max_min[,"log2FoldChange"])
	df[rownames(subset(df,log2FoldChange=="-Inf")),"log2FoldChange"]=min(max_min[,"log2FoldChange"])




	q <- ggplot(df, aes(log2FoldChange, -log10(pval), color = threshold)) 
	    
	q = q + geom_point(alpha=0.7, size=0.5) 
	q = q +  scale_color_manual(values=c("blue","grey","red")) 
	q = q + xlab("log2(Fold Change)") + ylab("-log10(p-value)") +labs(color = legend_text) 
	q = q + geom_vline(xintercept = 1, alpha = .9,color="black",linetype="dashed", size = 0.25) 
	q = q + geom_vline(xintercept = -1, alpha = .9,color="black",linetype="dashed", size = 0.25) 
	q = q + geom_hline(yintercept = -log10(0.05), color="black",alpha = .9,linetype="dashed", size = 0.25) 
	q = q + theme(legend.title = element_text(size = rel(0.8)))
	q1 = q + theme_bw()
	#¿¿¿¿¿¿¿¿¿¿¿¿¿¿¿
	#q1 = q1 + theme(axis.line = element_line(size=1, colour = "black"))   ## ¿¿¿¿¿¿¿¿¿¿¿¿¿¿¿
	#¿¿¿¿¿¿¿¿¿
	q1 = q1 + theme(axis.text = element_text(size = 13, color = "black", face = "bold"))

	#¿¿¿¿¿¿¿
	q1 = q1 + theme(axis.title = element_text(size = 15, color = "black", face = "bold"))

	#¿legend¿¿¿¿¿¿
	q1 = q1 + theme(legend.text= element_text(size=12, color="black",  vjust=0.5, hjust=0.5))

	#¿legend¿title¿¿¿
	q1 = q1 + theme(legend.title= element_text(size=12, color="black",vjust=0.5, hjust=0.5))


		#scale_fill_continuous(guide = guide_legend(title = "V"))
	    #guides(fill=guide_legend(title.theme = element_text(size=0.1,colour="red")))
	ggsave(paste(V_out,".pdf",sep=""),height = 5.8)

	ggsave(paste(V_out,".png",sep=""),height=5.8)
	
	df$log2AverageIntensity <- 0.5 * log2((df$baseMeanA+1) * (df$baseMeanB+1))
	q2 <- ggplot(df, aes(log2AverageIntensity, log2FoldChange, color = threshold))
	q2 = q2 + geom_point(alpha=0.7, size=0.5) + scale_color_manual(values=c("blue","grey","red")) 
	    #ylim(c(-10, 10)) +  #ylim(c(0, 10)) +#geom_vline(x = -1, size = 0.05, alpha = .5) +
	q2 = q2 + xlab("A") + ylab("M") +labs(color = legend_text)
	q2 = q2 + theme(legend.title = element_text(size = rel(0.8)))
		#scale_fill_continuous(guide = guide_legend(title = "V"))
	    #guides(fill=guide_legend(title.theme = element_text(size=0.1,colour="red")))
	q2 = q2 + theme_bw()
        #¿¿¿¿¿¿¿¿¿¿¿¿¿¿¿
        #q1 = q1 + theme(axis.line = element_line(size=1, colour = "black"))   ## ¿¿¿¿¿¿¿¿¿¿¿¿¿¿¿
        #¿¿¿¿¿¿¿¿¿
        q2 = q2 + theme(axis.text = element_text(size = 13, color = "black", face = "bold"))

        #¿¿¿¿¿¿¿
        q2 = q2 + theme(axis.title = element_text(size = 15, color = "black", face = "bold"))

        #¿legend¿¿¿¿¿¿
        q2 = q2 + theme(legend.text= element_text(size=12, color="black",  vjust=0.5, hjust=0.5))

        #¿legend¿title¿¿¿
        q2 = q2 + theme(legend.title= element_text(size=12, color="black",  vjust=0.5, hjust=0.5))

	q2
	ggsave(paste(MA_out,".pdf",sep=""),height=5.8)
	ggsave(paste(MA_out,".png",sep=""),height=5.8)


#	plot_singlt=c(out,q1,q2)
#	plot=c(plot,plot_single)


}
