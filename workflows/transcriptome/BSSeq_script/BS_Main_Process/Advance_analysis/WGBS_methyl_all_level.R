suppressMessages(library("optparse"))
option_list <- list(
  make_option(c("-c","--cx"),type="character",help="cx"),
  make_option(c("-p","--prefix"),type="character",help="prefix"),
  make_option(c("-o","--outdir"),type="character",default="./",help="outdir")
)
opt <- parse_args(OptionParser(option_list=option_list))
if(is.null(opt$cx)|is.null(opt$prefix)){
  print_help(OptionParser(option_list=option_list));
  stop("must give -c/--cx and -p/--prefix ", call.=FALSE)
 }

library("ggplot2")

df <- read.delim(opt$cx,head=F,stringsAsFactors = F)
df <- df[(df[,4]+df[,5]>0,]
df$level<-df[,4]/(df[,4]+df[,5])
df$level2<-cut(df$level,seq(0,1,0.1),seq(10,100,10),include.lowest=T)
df2 <-as.data.frame(table(df$level2,df$V6))
df2$total<-rep(as.vector(tapply(df$level2,df$V6,length)),each=10)
df2$prop<-df2$Freq/df2$total*100
colnames(df2)<-c("mC_level","Type","Freq","Total","prop")
ggplot(data=df2,aes(mC_level,prop,group=Type,color=Type))+geom_point()+geom_line() +theme(legend.position = c(0.0767, 0.895)) +labs(x = "Methylation level(%)", y = "Percentage of total mC", 
+     colour = NULL)

#pdf_name=paste(opt$outdir,paste0(opt$prefix,"_methylation_level.pdf"),sep="/")
ggsave(paste(opt$outdir,paste0(opt$prefix,"_methylation_level.pdf"),sep="/"),width = 10, height = 8)
ggsave(paste(opt$outdir,paste0(opt$prefix,"_methylation_level.png"),sep="/"),width = 10, height = 8)
write.table(df2,paste(opt$outdir,paste0(opt$prefix,"_methylation_level.txt"),sep="/"),sep="\t",quote=F)


