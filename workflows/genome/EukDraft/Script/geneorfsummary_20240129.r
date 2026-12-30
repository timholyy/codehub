library(ggplot2)

args<-commandArgs(TRUE)
data=read.table(args[1],header=T,sep="\t",quote='')
reasult=data.frame()
#data
reasult[1,1]="CAZy";reasult[1,2]=colSums(data[8]!="-")
reasult[2,1]="CARD";reasult[2,2]=colSums(data[10]!="-")
reasult[3,1]="DFVF";reasult[3,2]=colSums(data[11]!="-")
reasult[4,1]="Signal";reasult[4,2]=colSums(data[12]!="-")
reasult[5,1]="Tmhmm";reasult[5,2]=colSums(data[13]!="-")
reasult[6,1]="Secretory";reasult[6,2]=colSums(data[14]!="-")
reasult[7,1]="TargetP";reasult[7,2]=colSums(data[15]!="-")
reasult[8,1]="T3SS";reasult[8,2]=colSums(data[16]!="-")
reasult[9,1]="NR";reasult[9,2]=colSums(data[17]!="-")
reasult[10,1]="COG";reasult[10,2]=colSums(data[18]!="-")
reasult[11,1]="KEGG";reasult[11,2]=colSums(data[21]!="-")
reasult[12,1]="SwissProt";reasult[12,2]=colSums(data[22]!="-")
reasult[13,1]="GO";reasult[13,2]=colSums(data[24]!="-")
reasult[14,1]="P450";reasult[14,2]=colSums(data[25]!="-")
reasult[15,1]="TCDB";reasult[15,2]=colSums(data[26]!="-")
reasult[16,1]="Pfam";reasult[16,2]=colSums(data[28]!="-")
reasult[17,1]="PHI";reasult[17,2]=colSums(data[29]!="-")
reasult[18,1]="MEROPS";reasult[18,2]=colSums(data[30]!="-")
reasult[19,1]="EffectorP";reasult[19,2]=colSums(data[31]!="Non-effector")


reasult$type=paste(reasult[,1],"(",reasult[,2],")")
ggplot(reasult,aes(V1,V2,fill=type))+geom_col()+
labs(fill="type",title="", x="", y="")+
#labs(fill="type",title="Gene Annotation  Number", x="Annotation type", y="Number of Gene")+
theme()+theme(axis.text.x = element_text(angle=30,vjust=1,hjust=1,size=10))
ggsave(paste(args[2],".png",sep = ""),width=8,height = 6)
ggsave(paste(args[2],".pdf",sep = ""),width=8,height = 6)

