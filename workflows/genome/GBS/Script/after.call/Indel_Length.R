library(ggplot2)                                                                                                                         
Args <-  commandArgs()
InDels_info <- read.table(Args[6],header=F,stringsAsFactors=F)
colnames(InDels_info) <- c("InDel","Length_of_InDels")
InDels_info$Type=""
InDels_info[InDels_info$Length_of_InDels<0,3]="Deletion"
InDels_info[InDels_info$Length_of_InDels>0,3]="Insert"
theme_set(theme_bw())
pic <- qplot(Length_of_InDels,data=InDels_info,xlab="InDel Length",ylab="Count",geom="histogram",binwidth=2,fill=Type)
jpgName=paste(Args[7],"Length_InDels.png",sep="_")
pdfName=paste(Args[7],"Length_InDels.pdf",sep="_")
ggsave(filename=jpgName,plot=pic)
ggsave(filename=pdfName,plot=pic)
					  
