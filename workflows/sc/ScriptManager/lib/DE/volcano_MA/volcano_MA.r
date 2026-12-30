#!/usr/bin/Rscript
library(ggplot2)

cat("\n----------------------------\n[Rscript] DE/volcano_MA/volcano_MA.r \n-------------------------\n")
argv <- commandArgs(TRUE)
if(length(argv)<2){
	cat("\nUSAGE:\n\tRscript /home/R05/Development/DESeq/V_MA.R <files> <directory> <pvalue> <FoldChange>\n")
	quit()
	n
}

file_data=read.table(argv[1],head=F)
dir=argv[2]
pvalue=0.05
fc=2
if(length(argv)>2){
	pvalue=as.numeric(argv[3])
	fc=as.numeric(argv[4])
}
cat("file_data: ",argv[1],"  \n")
cat("outdir: ",argv[2]," \n")
cat("pvalue: ",pvalue,"\n")
cat("FoldChange: ",fc ,"\n\n")
fc= log2(fc)
pfc=fc*(-1)
plot=c()
for( i in rownames(file_data)){
	#in_file=paste(dir,"/",as.character(file_data[i,2]),sep="")
	in_file=as.character(file_data[i,2])
	V_out=paste(dir,"/",as.character(file_data[i,1]),".Volcano",sep="")
	MA_out=paste(dir,"/",as.character(file_data[i,1]),".MA",sep="")
	control_group=unlist(strsplit(as.character(file_data[i,1]),"_vs_"))[1]
	case_group=unlist(strsplit(as.character(file_data[i,1]),"_vs_"))[2]
	legend_text=paste("     Control: ",control_group,"\n","     Treat:    ",case_group,'\n',sep="")
	df <- read.table(in_file, sep = "\t",stringsAsFactors = F, quote = "", header = T)
	colnames(df)[c(3,4)]=c("baseMeanA","baseMeanB")
	miR <- df[,1]
	df <- df[, -1]
	df=subset(df,baseMean>0)
	f <- function(x){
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
	up=df[(df[5]>fc)&(df[6]<pvalue),]
	down=df[(df[5]<pfc)&(df[6]<pvalue),]
	nodiff=df[(df[6]>=pvalue)|(abs(df[5])<=fc),]
	df[rownames(up),"threshold"]="Up-Regulation"
	df[rownames(down),"threshold"]="Down-Regulation"
	df[rownames(nodiff),"threshold"]="NoDiff"
#	df$threshold <- apply(df, 1, f)
	max_min=subset(df,!grepl("Inf",log2FoldChange))
	max_min=subset(max_min,!is.na(log2FoldChange))
	df[rownames(subset(df,log2FoldChange=="Inf")),"log2FoldChange"]=max(max_min[,"log2FoldChange"])
	df[rownames(subset(df,log2FoldChange=="-Inf")),"log2FoldChange"]=min(max_min[,"log2FoldChange"])
	up_count=dim(df[df$threshold=="Up-Regulation",])[1]
	down_count=dim(df[df$threshold=="Down-Regulation",])[1]
	no_count=dim(df[df$threshold=="NoDiff",])[1]

	df[df$threshold=="Up-Regulation","threshold"] = paste("Up (",up_count,")",sep="")
	df[df$threshold=="Down-Regulation","threshold"] = paste("Down (",down_count,")",sep="")
	df[df$threshold=="NoDiff","threshold"] = paste("NoDiff (",no_count,")",sep="")

	col_value=c()
	if(dim(df[grepl("Down",df$threshold),])[1]!=0){
		col_value=c(col_value,"blue")
	}
	if(dim(df[grepl("NoDiff",df$threshold),])[1] !=0){
		col_value=c(col_value,"grey")
	}
	if(dim(df[grepl("Up",df$threshold),])[1] !=0){
                col_value=c(col_value,"red")
        }
	
	print(col_value)
	q <- ggplot(df, aes(log2FoldChange, -log10(pval), color = threshold)) 
	    
	q = q + geom_point(alpha=0.7, size=0.5) 
#	q = q + ylim(c(0,2.5))
	q = q +  scale_color_manual(values=col_value) 
	q = q + xlab("log2(Fold Change)") + ylab("-log10(p-value)") +labs(color = legend_text) 
	q = q + geom_vline(xintercept = fc, alpha = .9,color="black",linetype="dashed", size = 0.25) 
	q = q + geom_vline(xintercept = pfc, alpha = .9,color="black",linetype="dashed", size = 0.25) 
	q = q + geom_hline(yintercept = -log10(pvalue), color="black",alpha = .9,linetype="dashed", size = 0.25) 
	q = q + theme(legend.title = element_text(size = rel(0.8)))
	q1 = q + theme_bw()
	q1 = q1 + theme(axis.text = element_text(size = 13, color = "black", face = "bold"))
	q1 = q1 + theme(axis.title = element_text(size = 15, color = "black", face = "bold"))
	q1 = q1 + theme(legend.text= element_text(size=12, color="black",  vjust=0.5, hjust=0.5))
	q1 = q1 + theme(legend.title= element_text(size=12, color="black",vjust=0.5, hjust=0.5))
	ggsave(paste(V_out,".pdf",sep=""),height =6)
	ggsave(paste(V_out,".png",sep=""),height=6)
	
	df$log2AverageIntensity <- 0.5 * log2((df$baseMeanA+1) * (df$baseMeanB+1))
	q2 <- ggplot(df, aes(log2AverageIntensity, log2FoldChange, color = threshold))
	q2 = q2 + geom_point(alpha=0.7, size=0.5) + scale_color_manual(values=col_value) 
	q2 = q2 + xlab("A") + ylab("M") +labs(color = legend_text)
	q2 = q2 + theme(legend.title = element_text(size = rel(0.8)))
	q2 = q2 + theme_bw()
        q2 = q2 + theme(axis.text = element_text(size = 13, color = "black", face = "bold"))
        q2 = q2 + theme(axis.title = element_text(size = 15, color = "black", face = "bold"))
        q2 = q2 + theme(legend.text= element_text(size=12, color="black",  vjust=0.5, hjust=0.5))
        q2 = q2 + theme(legend.title= element_text(size=12, color="black",  vjust=0.5, hjust=0.5))
	q2
	ggsave(paste(MA_out,".pdf",sep=""),height=6)
	ggsave(paste(MA_out,".png",sep=""),height=6)

}
