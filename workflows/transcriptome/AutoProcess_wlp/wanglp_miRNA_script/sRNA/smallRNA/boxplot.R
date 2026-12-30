library(ggplot2)
#library(ggplot2,lib.loc="/home/transcriptome/Work/Shenl/bin/R.lib/")
library("reshape2")
argv <- commandArgs(TRUE)
#argv=c("vvi.circRNA_TPM.txt","vvi","4")
if(length(argv)==0){
        cat("\nUSAGE:\n")
        cat("\n\tRscript boxplot.R <vvi.circRNA_TPM.txt> <vvi> <exp_count>\n\n")
        q()
        n
}



file=argv[1]
out=argv[2]
exp_count_para=argv[3]

#df <- read.table(file,header = F,sep = "\t")
xx=read.table(file,header=F,row.names=1,sep="\t")
colnames(xx)=as.character(t(xx[1,]))
xx=subset(xx,rownames(xx)!=rownames(xx)[1])
xx1=matrix(as.numeric(as.matrix(xx)),nrow=nrow(xx))
colnames(xx1)=colnames(xx)
rownames(xx1)=rownames(xx)

exp_count <- function(x){
	x=as.numeric(as.character(x))
	exp_count=length(x[x>0])
	return(exp_count)
}

df=data.frame(xx1)
colnames(df)=colnames(xx1)############################

df[,"exp_count"]=apply(df,1,exp_count)
#df=subset(df,exp_count>exp_count_para)
df=df[,-dim(df)[2]]
df$Ensembl.ID=rownames(df)


df1 <- melt(df,id.vars="Ensembl.ID",value.name="TPM",variable.name="Sample")
p1<-ggplot(df1) +geom_violin(aes(x=Sample,y=log10(TPM),fill=Sample),alpha=0.7) +
    #geom_jitter(aes(x=Sample,y=log10(TPM)))
    xlab("Sample")+ylab("Log10(TPM)")+
    theme_bw()+
    theme(axis.text = element_text(size = 13, color = "black", face = "bold",hjust=1),
          #axis.line = element_line(size=1, colour = "black"),
          axis.title = element_text(size = 15, color = "black", face = "bold"),
          legend.text= element_text(size=12, color="black",  vjust=0.5, hjust=0.5),
          legend.title= element_text(size=15, color="black", face = "bold", vjust=0.5, hjust=0.5),
          panel.grid.major= element_line(color = "white"),
          panel.grid.minor =element_line(color= "white"))


ggsave(paste(out,".vioplot.png",sep=""),width=7,height=5)
ggsave(paste(out,".vioplot.pdf",sep=""),width=7,height=5)


q1=ggplot(df1)+ geom_boxplot(aes(x=Sample,y=log10(TPM),fill=Sample),alpha=0.8)+xlab("Sample")+ylab("Log10(TPM)")
#再加上坐标轴（无刻度、无标签）
q1 = q1 + theme(axis.line = element_line(size=1, colour = "black"))   ## 再加上坐标轴（无刻度、无标签）
#修改坐标轴刻度标签
q1 = q1 + theme(axis.text = element_text(size = 13, color = "black", face = "bold",angle=45,hjust=1))

#修改坐标轴标签
q1 = q1 + theme(axis.title = element_text(size = 15, color = "black", face = "bold"))

#对legend的内容做修改
q1 = q1 + theme(legend.text= element_text(size=12, color="black",  vjust=0.5, hjust=0.5))

#对legend的title做修改
q1 = q1 + theme(legend.title= element_text(size=15, color="black", face = "bold", vjust=0.5, hjust=0.5))


#q = qplot(sample,log(TPM+1),data=df1,geom="boxplot",fill=sample,xlab="",ylab="log10(TPM+1)",main = "RPKM Distribution")
q1
ggsave(paste(out,".boxplot.pdf",sep=""),width=7,height=5)
ggsave(paste(out,".boxplot.png",sep=""),width=7,height=5)

