library(ggplot2)
in_file <- commandArgs(TRUE)[1]
out_dir <- commandArgs(TRUE)[2]

file <- file(in_file,"r")
snp=""
indel=""
ts_tv=""
line=readLines(file,n=1)
while(length(line) != 0) {
	if(line=="Snp:"){
		tt=1
		line=readLines(file,n=1)
		next
	}else if (line=="Indel:"){
		tt=2
		line=readLines(file,n=1)
		next
	}else if (line=="Ts/Tv:"){
		tt=3
		line=readLines(file,n=1)
		next
	}else if (regexpr("Ts/Tv ratio",line)==1){
		ratio=paste(strsplit(line, "\t") [[1]][1],strsplit(line, "\t") [[1]][2],sep=" : ")
		line=readLines(file,n=1)
		next
	}
	
	if(tt==1){
		snp =paste(snp,line,sep="\n")
	}else if(tt==2){
		indel =paste(indel,line,sep="\n")
	}else if(tt==3){
		ts_tv=paste(ts_tv,line,sep="\n")
	}
	line=readLines(file,n=1)
}
close(file)
SNP=read.table(text=snp,head=T)
INDEL=read.table(text=indel,head=T)
TS_TV=read.table(text=ts_tv,head=T,sep="\t")

### SNP plot ###
snp_df=data.frame(Sample=rep(SNP$Sample,times=2),Number=c(SNP$Homo,SNP$Hete),type=rep(c("Homo","Hete"),each=length(SNP$Sample)))
snp_df$Sample = factor(snp_df$Sample, levels=as.character(SNP[,1]))
label=c()
for(i in c(1:length(SNP$Sample))){
        label=c(label,SNP[i,2],SNP[i,3])
}
width=length(SNP$Sample)*1.2
font_size=length(SNP$Sample)*0.1
##ËõÐ¡×ÖÌå
limit_size=4

q1 <- ggplot(snp_df, aes(x=Sample,y=Number,fill=type))+
	geom_bar( stat = "identity",width = 0.5, position="stack")+
	geom_text(label=label,position=position_stack(.9), vjust=1.5,size=0.6)+
	theme_bw()+
	theme(legend.text=element_text(size=limit_size))+
	theme(legend.title=element_text(size=limit_size))+
	theme(panel.grid.major =element_blank(), panel.grid.minor = element_blank())+
	theme(axis.text=element_text(size=(limit_size-1.5)),axis.title.x=element_text(size=limit_size),axis.title.y=element_text(size=limit_size))

#ggsave(paste(out_dir,"Snp_Stat.pdf",sep="/"),q1)
#ggsave(paste(out_dir,"Snp_Stat.png",sep="/"),q1)

ggsave(paste(out_dir,"Snp_Stat.pdf",sep="/"),q1,width = width, height = width*0.75,limitsize = FALSE)
ggsave(paste(out_dir,"Snp_Stat.png",sep="/"),q1, width = width, height = width*0.75,limitsize = FALSE)
 
### INDEL plot ###
indel_df=data.frame(Sample=rep(INDEL$Sample,times=2),Number=c(INDEL$Homo,INDEL$Hete),type=rep(c("Homo","Hete"),each=length(INDEL$Sample)))
indel_df$Sample = factor(indel_df$Sample, levels=as.character(INDEL[,1]))
label=c()
for(i in c(1:length(INDEL$Sample))){
        label=c(label,INDEL[i,2],INDEL[i,3])
}
width=length(INDEL$Sample)*1.2
font_size=length(INDEL$Sample)*0.2
q2 <- ggplot(indel_df, aes(x=Sample,y=Number,fill=type))+
        geom_bar( stat = "identity",width = 0.5, position="stack")+
        geom_text(label=label,position=position_stack(.9), vjust=1.5,size=0.6)+
        theme_bw()+
	theme(legend.text=element_text(size=limit_size))+
	theme(legend.title=element_text(size=limit_size))+
	theme(panel.grid.major =element_blank(), panel.grid.minor = element_blank())+
	theme(axis.text=element_text(size=(limit_size-1.5)),axis.title.x=element_text(size=limit_size),axis.title.y=element_text(size=limit_size))

#ggsave(paste(out_dir,"Indel_Stat.pdf",sep="/"),q2)
#ggsave(paste(out_dir,"Indel_Stat.png",sep="/"),q2)

ggsave(paste(out_dir,"Indel_Stat.pdf",sep="/"),q2,width = width, height = width*0.75,limitsize = FALSE)
ggsave(paste(out_dir,"Indel_Stat.png",sep="/"),q2, width = width, height = width*0.75,limitsize = FALSE)

### TS_TV plot ###
TS_TV$Genetype = factor(TS_TV$Genetype, levels=as.character(TS_TV[,1]))
width=length(TS_TV$Genetype)*0.8
font_size=length(TS_TV$Genetype)*0.2
q3 <- ggplot(TS_TV, aes(x=TS_TV$Genetype,y=TS_TV$Number))+
        geom_bar( stat = "identity",width = 0.5, position="dodge",fill="steelblue")+
        geom_text(label=TS_TV$Number,position=position_stack(.9), vjust=1.5,size=2.5)+
	labs(x="Genetype",y="Number")+
	annotate('text',x=length(TS_TV$Genetype)/2,y=max(TS_TV$Number),label=ratio)+
        theme_bw()+
        theme(panel.grid.major =element_blank(), panel.grid.minor = element_blank(),axis.text.x = element_text(angle = 45, vjust = 0.5))

ggsave(paste(out_dir,"Ts_Tv_Stat.pdf",sep="/"),q3,width = width, height = width*0.75)
ggsave(paste(out_dir,"Ts_Tv_Stat.png",sep="/"),q3, width = width, height = width*0.75)
