library(ggplot2)
Argv=commandArgs(TRUE)
if(length(Argv)==0){
 	cat("\nUSAGE:\n")
	cat("\tRscript /home/R05/Development/CIRCexplorer2_bin/TPM.density.R <vvi.circRNA_TPM.txt> <out_prefix>\n\n")
	q()
	n

}

count_TPM=Argv[1]
out=Argv[2]

#setwd("D:/Documents and Settings/Administrator/Desktop/mywork/circleRNA/Result/½á¹û/6_DEGs")
#count_TPM="reads_counts_TPM.txt"
data1=read.table(count_TPM,head=F,row.names=1,nrow=2)
data=read.table(count_TPM,head=T,row.names=1) #column(2---(n-1)/2) is reads counts, column((n-1)/2---n) is TPM
colnames(data)=t(data1[1,])

TPM=log10(data)
#TPM=log10(data[,c((dim(data)[2]/2+1):dim(data)[2])]+1)

dfs=data.frame()

for(i in c(1:dim(TPM)[2])) {
  col=unlist(strsplit(colnames(TPM)[i],".",fixed = TRUE))[1]
  df=data.frame(counts=TPM[,i],sample=rep(col,dim(TPM)[1]))
  dfs=rbind(dfs,df)
}

lim_max <- function(value){
        #Top2Digit=as.numeric(substr(value,1,2))
	value_litter=0;
        if(value<1){
		value_litter=value
		value=value*100
       }else if(value<11){
		value_litter=value
		value=value*10
	}
        if(value<0){
                print("[Warning]: Please contant @WangLingping check script\n")
                q()
                n
        }
        DigitCountTransConstant=nchar(ceiling(value))-2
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
        if(value_litter<1){
		Internal=Internal/100
	}else if(value_litter<11){
		Internal=Internal/10
	}
        return(c(group,Internal))
}

	temp=dfs[dfs[,1]>0,]
	a=tapply(temp[,1],temp[,2],density)
	x_max=max(a[[names(a)[[1]]]]$y)
	for(i in names(a)){
		x_max=max(x_max,a[[i]]$y)
	}
	print(paste("ymax: ",x_max,sep=""))
        internal=lim_max(x_max)[1]
        ylim_max=lim_max(x_max)[2]
        ybreaks=seq(0,ylim_max*internal,ylim_max)
        ylimits=c(0,ylim_max*internal)


q1 = ggplot(dfs)+ geom_density(aes(fill=sample,x=counts),alpha=0.3)+xlab("log10(FPKM)")+ylab("Density")
#¿¿¿¿¿¿¿¿¿¿¿¿¿¿¿
q1 = q1 + theme(axis.line = element_line(size=1, colour = "black"))   ## ¿¿¿¿¿¿¿¿¿¿¿¿¿¿¿
q1 = q1 + scale_y_continuous(breaks=ybreaks,limits=ylimits)
#¿¿¿¿¿¿¿¿¿
q1 = q1 + theme(axis.text = element_text(size = 13, color = "black", face = "bold"))

#¿¿¿¿¿¿¿
q1 = q1 + theme(axis.title = element_text(size = 15, color = "black", face = "bold"))

#¿legend¿¿¿¿¿¿
q1 = q1 + theme(legend.text= element_text(size=12, color="black",  vjust=0.5, hjust=0.5))

#¿legend¿title¿¿¿
q1 = q1 + theme(legend.title= element_text(size=15, color="black", face = "bold", vjust=0.5, hjust=0.5))

q1
ggsave(paste(out,".FPKM.density.pdf",sep=""),width=7,height=5)
ggsave(paste(out,".FPKM.density.png",sep=""),width=7,height=5)
